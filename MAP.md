# MAP: figure panels, numbers, scripts and outputs (FathomScan-DEPTH paper, draft 12)

The analyses behind the manuscript (draft 12), copied from the lab's working folders on 9 Dec 2026; nothing was run
again for this repository. Commit ids (for example e35bd90) name versions in the development history of FathomScan and
DEPTH, which is not public. "Item NN" and numbered folders such as `13_depth_0_5_0` name the deliveries of the DEPTH
analyses (`depth_paper_data/`).

## Layout

| Folder | What | Mirrors |
|---|---|---|
| `figures/` | The figure code: every local module that `figs_v12.py` imported when all keys of its `FIGURES` dict were rendered on 9 Dec 2026 (traced with `sys.addaudithook`), plus `gt_results_read.py` and `gt_results_check.py` that the E8 scoring imports | the paper folder (`C:\Users\USER\FathomScan-paper`) root; `figures/analysis/` = its `analysis/`; `figures/GT_gt1_export/` = `C:\Users\USER\Downloads\GT_gt1_export` |
| `fathomscan/` | The FathomScan analyses and the scripts that made the figures' data and picture assets | paper-folder paths at the root (`analysis/`, `benchmark/`, `experiments/`, top-level `make_*.py`); `fathomscan/FathomScan-tmp/...` = `C:\FathomScan-tmp\...`; `fathomscan/FathomScan-data/...` = `E:\Ryoma\FathomScan-data\...`; `fathomscan/GT_gt1_export/` = `C:\Users\USER\Downloads\GT_gt1_export` |
| `outputs/` | The numerical outputs (JSON, CSV, JSONL, TXT, numeric NPZ/NPY) behind the figures and Supplementary Table 1 | paper-folder paths at the root (`outputs/analysis/...`, `outputs/figures/v9/assets/...`); `outputs/FathomScan-tmp/...`, `outputs/FathomScan-data/...`, `outputs/GT_gt1_export/...` as above |

Because `outputs/` mirrors the paper folder, copying `figures/`, `fathomscan/` and `outputs/` into one folder puts
every staged file where the code looks for it (`HERE / "analysis" / ...`, `HERE / "figures" / ...`). Paths outside the
paper folder are absolute in the code and are listed at the end ("Paths the scripts expect").

`analysis/vs120/` (scripts and results) was taken from the Z: copy `paper/analysis/vs120/`, where those scripts live;
the microscope PC's paper folder holds only its `results/` (`fig5j_data.json` and `vs120_truth.json` are identical in
both). Everything else comes from the microscope PC (where `figs_v12.py`, `fig2_v10.py` and
`analysis/fig_e8_benchmark_draft.py` are newer than the Z: copies).

## Software the figures and analyses ran on (not staged: both apps are public)

| What | Version |
|---|---|
| FathomScan imported by the figure code (`fathomscan._depth`, `fathomscan.tiling`) and by the E8 scripts | `C:\FathomScan-tmp\main-d7bbc3b` (FathomScan main at d7bbc3b) |
| FathomScan used by the asset scripts (`sys.path.insert(0, "C:/Users/USER/FathomScan")`) | the working clone, now `b6e8dcf` "FathomScan 1.0.0" (9 Dec); the assets were made at the commits named in each script's docstring (e.g. e35bd90, 5596722, d7bbc3b) |
| DEPTH (`depth_gui`, `depth_registration` 0.5.0 editable) | `C:\Users\USER\DEPTH`, now `1df6b16` "DEPTH 1.0.0"; the placements in the figures are DEPTH 5596722 (piece-masks + lobe pivot, 9 Dec) |
| Python environment (figures) | conda env `zaberscope`: Python 3.10.20, numpy 1.26.4, scipy 1.13.1, PySide6 6.11.1, Pillow 12.3.0, tifffile |
| Other environments named in docstrings | `<fsbench-venv>` (BaSiC/CIDRE/Fiji runs), `<cp3-venv>` (Cellpose 3), `fathomscan-depth` env (replays), gpu10's `vs120-venv` + Fiji/Jython (VS120 reading) |

## How to run

- **All figures:** `python figs_v12.py` (or `python figs_v12.py 1 2 3 4 5 6 ED1 ED2 ED3 ED4 ED6 ED7 ED8 ED9 ED10`) in
  `figures/` with `outputs/` merged in -> `figures/v12/Fig*.png/.pdf`, `ExtDataFig*.png/.pdf`. Render with
  `QT_QPA_PLATFORM=windows` (offscreen Qt has no fonts). The vector sources (`figs_v12_sources.py`) re-draw the draft 10/11
  panels that `figs_v12.py` places; `python figs_v12_sources.py check` compares them with their PNGs.
- **Extended Data numbering.** The code keys keep the image-file numbers; the manuscript renumbers Extended Data in
  order of first citation (`drafts/v12_text.py`, `RENUM`): code ED1 = ED Fig. 1, ED7 = 2, ED8 = 3, ED9 = 4, ED10 = 5,
  ED2 = 6, ED3 = 7, ED4 = 8, ED6 = 9. Below, figures are named as in the manuscript, with the code key.
- **An analysis:** `python <script> [args]` as in the "Command" column; most write next to themselves
  (`analysis/<name>.json`). Commands are the ones the scripts' docstrings give; arguments in `<>` are data folders on E:.
- Data that the figures read but that are **not staged** (pictures, files over 50 MB, the experts' results files) are marked *left out* below; the figure code cannot run without them.

## Figures, panel by panel

Data paths are relative to the paper folder unless they start with `C:`/`E:`. "Staged as" is under `outputs/`.

### Fig. 1 (code key `1`; `figs_v12.fig1`, `fig1c_two`; source `fig1_v10.py`)

| Panel | Data read | Made by | Command |
|---|---|---|---|
| a1 survey / slides | `figures/v9/assets/wb_slide{1-4}_rgb.npy` (*left out: picture*) | `fathomscan/fig1a_step1_wholebrain.py` (scan_20261019_162453 on E:) | `python fig1a_step1_wholebrain.py` |
| a2 focus decision, d whole slide, e same square | `figures/assets/wholeslide_final.npz` (*left out: picture crops*); the 4x/10x/20x scans' `records.jsonl` + `TileConfiguration_ch385.txt` (staged as `outputs/FathomScan-data/from_C_ZaberScope/speed_2026-10-02/...fin_new_02...`, `.../obj10x_2026-10-06/...s8_rep1...`, `.../obj20x_campaign2/...s8_patch20x...`); `analysis/twentyx_same_place.json`; stitched `stitched_ch385.tif` of those scans (*left out: raw images, 73-892 MB*) | `figures/make_figures.py` (`slide_assets`, caches the npz), `fathomscan/analysis/twentyx_same_place.py`; scans by FathomScan via `fathomscan/analysis/experiments/run_gui_scan.py` | `python twentyx_same_place.py` |
| a3 stitched slide | `figures/v9/assets/slide2_rgb.npy` (*left out: picture*) | `fathomscan/fig_assets_v9.py` (run E) | `python fig_assets_v9.py` |
| a4 DEPTH's reading | `figures/v9/assets/s1_canvas.npy` (*left out: picture*), `s1_pred.npz` (staged), `s1_piece_cells.npy` (staged) | `fathomscan/make_fig1_reading.py` (replay_runElobe); `s1_piece_cells.npy`: no writer found (see Untraced) | `python make_fig1_reading.py <replay folder> 6000` |
| a5 placed section | `figures/v9/assets/s1_placed_snapped.png` (*left out*) + `.json` (staged) | `fathomscan/make_fig1_placed.py` | `python make_fig1_placed.py <replay folder>` |
| a6 3D brain | `figures/v9/assets/explorer_3d_wholebrain.npy` (*left out: screenshot*) | `fathomscan/fig_assets_v9.py` (from the explorer screenshot `wholebrain_1019_explorer_3d.png`) | as above |
| b one-click timeline | `figures/v9/assets/timeline_fast3b.json`; `E:\...\tmp_from_C_20261021\round2_runs\speed_E\...\records.jsonl` (staged) | `fathomscan/fig_assets_v11_timeline.py` from the fast_3b run log (`E:\Ryoma\FathomScan-data\bench_nov26_runs\fast_3b`); run by `fathomscan/FathomScan-tmp/bench_nov26/run4x_scan.py` | `python fig_assets_v11_timeline.py` |
| c two sections, DeepSlice vs DEPTH | `figures/v12/src/fig1c2/fig1c2.json`, `brain.json` (staged), `s013_*.png`, `s059_*.png`, `brain_*.png` (*left out*) | `fathomscan/analysis/v12_fig1c_lines.py`, `v12_fig1c_pick.py`, `v12_fig1c_brain.py`; DeepSlice by `fathomscan/FathomScan-tmp/v12_panels/ds_run.py` | `python analysis/v12_fig1c_lines.py`; `python analysis/v12_fig1c_brain.py` |
| (read by the draft-10 source, not shown in v12) | `analysis/final_summary.json`, `fourx_timing_final.json`, `tenx_timing_final.json`, `twentyx_timing.json`, `tenx_wholeslide_20261201.json` | see Fig. 5g | |

### Fig. 2 (code key `2`; `figs_v12.fig2`, `fig2c`; sources `figs_v9` "4" = `fig4_v10.py`, `schem_v9_depth.py`, `figs_v9_depthdata.py`)

| Panel | Data read | Made by | Command |
|---|---|---|---|
| a network + six maps | `figures/v9/assets/s1_canvas.npy` (*left out*), `s1_pred.npz`, `s1_piece_cells.npy`, `s1_placed_snapped.png` (*left out*); `depth_paper_data/p_*.png` (*left out*) | `make_fig1_reading.py`; `p_*.png`: DEPTH training PC, `Z:\People\Ryoma\DEPTH-paper-data\09_schematics` | |
| b plane per piece | `depth_paper_data/13_depth_0_5_0/item06/piece_outputs.csv`, `series.json` | DEPTH training PC: `Z:\People\Ryoma\DEPTH-paper-data\13_depth_0_5_0\` (item 06), `06_edfig13a_piece_outputs` | see that item's README |
| c uncertainty vs error | `figures/v12/src/item21/binned.csv`, `per_section_b.csv`, `summary.json` | `Z:\People\Ryoma\DEPTH-paper-data\21_uncertainty_vs_error\code\item21_uncertainty.py`, `item21_summary.py` | see that README |
| d DEPTH-slide | `depth_paper_data/11_slide_model/schematic_slide/slide_model_output.npz` (*left out: slide image + maps*) | `Z:\People\Ryoma\DEPTH-paper-data\11_slide_model` | |
| (also read) | `depth_paper_data/per_section_errors_v050.csv`, `13_depth_0_5_0/item10/pairwise_distances.csv`, `t_*.png` (*left out*) | DEPTH training PC items 10, 13 | |

### Fig. 3 (code key `3`; `figs_v12.fig3`, `fig3b`; sources `fig4_v10.py`, `v11/ExtDataFig8` = `figs_v9` ED12 + `ed_v11_schem.py`)

| Panel | Data read | Made by |
|---|---|---|
| a training data, generator | `depth_paper_data/t_*.png` (*left out*), `04/tile*_coords.npz`, `04/tiles.csv`, `04/render_only/tiles.csv` (staged), `04/tile*_image.png` (*left out*) | `Z:\People\Ryoma\DEPTH-paper-data\04_edfig11_synthetic_gallery`, `01_fig4b_training_examples`, `09_schematics` |
| b ablations | `figures/v12/src/item22/per_section_errors_ablations.csv`, `damage_per_image_ablations.csv` (+ the item's other CSVs) | `Z:\People\Ryoma\DEPTH-paper-data\22_ablations` |
| c, d distance to experts, per region/series | `depth_paper_data/per_section_errors_v050.csv`, `13_depth_0_5_0/item10/pairwise_distances.csv`; statistics `analysis/fig_stats.json` | DEPTH training PC items 10 and 13; P values by `figures/analysis/fig_stats.py` |
| (ED-Fig-3 source rows) | `depth_paper_data/08/validation_curve.csv` | item 08 |

### Fig. 4 (code key `4`; `figs_v12.fig4`, `_e8`, `e8_paired`, `e8_examples`; `analysis/fig_e8_benchmark_draft.py`; sources `figs_v10_fig5.py`, `figs_v9_oct29.py`, `figs_v9_slide.py`)

| Panel | Data read | Made by | Command |
|---|---|---|---|
| a damage types | `depth_paper_data/03/type*_image.png` (*left out*), `03/type3_labels.npz` (staged) | `Z:\People\Ryoma\DEPTH-paper-data\03_fig5a_damage_examples` | |
| b, c error by damage type | `depth_paper_data/13_depth_0_5_0/item03/damage_per_image.csv`; statistics `analysis/fig_stats.json` | item 13 (03); `figures/analysis/fig_stats.py` | `python analysis/fig_stats.py` |
| d four sections of our brain | `C:\FathomScan-tmp\v12_panels\render\s{007,017,065,079}_{deepslice,pipeline}.png` (*left out*), `render/ap_pipeline.json` (staged) | `_deepslice`: `fathomscan/analysis/v12_render_concept.py` (DeepSlice via `v12_panels/ds_run.py`); `_pipeline` + `ap_pipeline.json`: `fathomscan/FathomScan-tmp/v12_panels/pipe_render_lobe.py` (on `app_render_lobe.py`; 25 Nov brain replay `C:\FathomScan-tmp\replay_nov25_5596722`); choice rules `v12_panels/CHOICE_RULES.md` | `cd v12_panels && python pipe_render_lobe.py 7 17 65 79`; `python analysis/v12_render_concept.py <folder> <out> 7 17 65 79` |
| e expert agreement (E8) | `experiments/E8_gt1/e8_distances.json` (staged; from the experts' results files, not included), `experiments/E8_gt1/crops.json` (staged), `C:\FathomScan-tmp\replay_gt1_5596722\slot{1-4}\atlas_registration.json` (staged) | `analysis/e8_distances.py` (helpers `score_e8_gt1.py`, `e8_map.py`); the replay by `fathomscan/FathomScan-tmp/speed1202/gt1.sh` + `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/replay.py`; `crops.json` by `fathomscan/experiments/E8_gt1/locate_crops.py` | `python analysis/e8_distances.py`; `CODE=... TAG=_5596722 sh speed1202/gt1.sh <label>` |
| g one intact, one damaged section | as e, plus the experts' results files (*not included*), `GT_gt1_export\gt1_s031.png`, `gt1_s059.png`, `_pieces.png` (*left out: pictures*), `gt_tool\pieces.json` (staged), `gt_tool\ontology.json`, `atlas_idx_u16.gz` (*left out: Allen atlas data*), replay `slot4\atlas_cache\overview_*.npy` (*left out: picture*) | `analysis/fig_e8_benchmark_draft.py`; the experts' tool and packages: `fathomscan/GT_gt1_export/` (README.txt) | |
| f series, h outline fit / torn piece | `figures/v9/assets/oct29/numbers.json`, `series.json`, `shots.json` (staged), its PNGs (*left out*) | `fathomscan/make_oct29_panels.py` (`numbers.json`, `series.json`, PNGs), `make_oct29_shots.py` (`shots.json`); 29 Oct brain replay | `python make_oct29_panels.py <replay folder> <capture.pkl>` |
| (also read) | `depth_paper_data/24_grouping_e35bd90/grouping_per_section.csv` | `Z:\People\Ryoma\DEPTH-paper-data\24_grouping_e35bd90` | |

### Fig. 5 (code key `5`; `figs_v12.fig5`, `seam_examples`, `flat_examples`; sources `fig2_v10.py`, `fig1_v10.py`, `fig3_v9.py`, `fig5j_vs120.py`, `figs_v7.py`, `make_figures.py`)

| Panel | Data read (staged under `outputs/` unless marked) | Made by (under `fathomscan/` unless marked) | Command |
|---|---|---|---|
| a, b 10x surface, variogram | `analysis/focus_variogram_slides.json`, `analysis/focus_surface.json`; `figures/assets/b2_slide10x.npz` (*left out: 66 MB, slide picture*) | `analysis/focus_variogram_slides.py` (reads the `b{1-4}_slide10x.npz` caches of `make_figures.slide_assets` and the 10x B1-B4 runs in `E:\Ryoma\FathomScan-data\obj10x_dec_runs`), `analysis/focus_surface.py` | `python focus_variogram_slides.py`; `python focus_surface.py` |
| c controller | (schematic) | `figures/fig2_v10.py` | |
| d replay: error vs time | `analysis/focus_strategies.json`, `focus_ablation.json`, `tenx_replay.json`, `tenx_replay_step4.json`, `tenx_surface.json`, `twentyx_surface.json` | `analysis/focus_strategies.py`, `focus_ablation.py`, `tenx_replay.py` (`tenx_replay_step4.json`: the same script with the 4-um verify step, out argument; NOTES 7 Oct), `tenx_surface.py`, `twentyx_surface.py` | `python focus_strategies.py <stack json> <code root> [out]`; `python tenx_replay.py <truth json> <records.jsonl> <code root> [out]` |
| e on the microscope, 4x/10x/20x | `analysis/fourx_wholeslide_final.json`, `tenx_replicates_final.json`, `twentyx_replicates_final.json`, `stats_e3.json`, `tenx_step_ab.json` | `analysis/fourx_replicates_final.py` / `tenx_replicates_final.py` / `twentyx_replicates.py` (the `*_final.json` names via their `out=` option), `stats_e3.py`; `tenx_step_ab.json` untraced | `python tenx_replicates_final.py`; `python twentyx_replicates.py base=<campaign> out=twentyx_replicates_final.json` |
| f time per field by phase | `analysis/final_summary.json` and the runs' `records.jsonl` | `analysis/speed_ab_summary.py` | `python speed_ab_summary.py fin` |
| g time vs area | `analysis/fourx_timing_final.json`, `tenx_timing_final.json`, `twentyx_timing.json`, `tenx_wholeslide_20261201.json` | `analysis/fourx_timing_final.py`, `tenx_timing_final.py`, `twentyx_timing.py`; `tenx_wholeslide_20261201.json` untraced (see below) | `python twentyx_timing.py [campaign]` etc. |
| h seams (ground truth, methods, wait) | `analysis/seam_methods_same_scan.json`, `headtohead_seams.json`, `headtohead_summary.json`; reg_1 scan's `registered_offsets.json`, `ashlar_positions.json`, `bigstitcher/bigstitcher_timing.json`, `mist/mist_timing.json` (staged under `outputs/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03/...`); `figures/assets/fig4_crops.npz`/`seam.npz` (*left out: picture crops*), `fig4_crops.json`, `fig4_profiles.json` (staged) | `analysis/seam_methods_same_scan.py`, `seam_truth.py`, `seam_placed_score.py`, `seam_paired.py`, `headtohead_seams.py`; offline stitchers `experiments/fiji_stitch.py`, `fiji_register_only.py`, `bigstitcher_register.py`, `ashlar_register.py`, `mist_register.py`, `mist_assemble_more.py`; reference frames `experiments/seam_reference.py`; crops `analysis/fig4_crops.py` | `python seam_methods_same_scan.py`; `python seam_truth.py <seam_reference dir> ...` |
| i flat field | `analysis/flats.json`, `basic_flat.json`, `cidre_flat.json`, `headtohead_flat.json`, `headtohead_flat_self.json`, `headtohead_radial.json`; `figures/assets/fig3_cidre_crop.npz` (*left out*) | `analysis/flats.py`, `basic_flat.py`, `cidre_flat.py` (+ `experiments/cidre/CidreRun.java`), `headtohead_flat*.py`, `headtohead_radial.py`, `cidre_crop.py`; uniform-slide references `analysis/uniform_flat.py`, `uniform_shift_fit.py`, `flat_combine.py`, `experiments/uniform_capture.py` | `<fsbench-venv>/python basic_flat.py` etc. |
| j-m VS120 | `analysis/vs120/results/fig5j_data.json` (+ every `results/*.json`: `vs120_seams_S*.json`, `vs120_sharp.json`, `fs_seams_B*.json`, `fs_seams_summary.json`, `grid_S*.json`, `locate.json`) | `analysis/vs120/` in order `vsimeta.py` -> `vsiexport.py jobs_half.txt` -> `vs120_locate.py` -> `vs120_focus.py` -> `vs120_sharp.py` -> `vs120_seamgrid.py` / `vs120_ygrid_tissue.py` -> `vs120_seams.py` -> `vs120_fig.py` (README.md there); FathomScan side `fs_seams.py`, `fs_seams_summarize.py`, `analysis/tenx_vs120_stacks.py`; then `make_fig5j_data.py` writes `fig5j_data.json` (reconstructed 9 Dec 2026 on the text PC; reproduces the file byte for byte) | see `analysis/vs120/README.md` |
| (cells, also read) | `analysis/cells_defocus_cp_default.json`, `cells_defocus_cp_tuned.json`, `cells_defocus_spots.json` | `analysis/cells_defocus.py` (detector/settings as arguments) then `cells_defocus_anchor.py` | `<cp3-venv>/python cells_defocus.py 24 cellpose ...` |

### Fig. 6 (code key `6`; `figs_v12.fig6`; `figs_v9_acc.py`, `figs_v9_time.py`)

| Panel | Data read | Made by | Command |
|---|---|---|---|
| a atlas window, b 3D | `figures/v9/assets/acc_20261112/shots.json` (staged), `f6b_window.png`, `f6c_explorer.png` (*left out*) | `fathomscan/make_acc_shots.py` (replay `C:\FathomScan-tmp\replay_nov12_5596722`, made by `FathomScan-tmp/speed1202/nov12.sh` + round14 `replay.py`) | `python make_acc_shots.py <replay folder>` |
| c timing | `figures/v9/assets/timing_20261106/timing_depth.json`, `timing_steps.json` (staged) | `timing_depth.json`: `fathomscan/figures/v9/assets/timing_20261106/depthtime.py`; `timing_steps.json`: the six replays `fig6t1-6` of `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/run.sh` + `replay.py` (NOTES.md; the json was gathered from their logs, no gathering script found) | `python depthtime.py <out.json> <replay folder>...` |
| d injection, areas, core | `acc_20261112/extent3d.json`, `fig6e_images.json`, `fig6e.json` (staged), `fig6e_ap*.npy`, `proj_*.npy` (*left out: pictures*); `C:\FathomScan-tmp\round26_5596722\signal.json`, `measure/regions.csv` (staged) | `fathomscan/FathomScan-tmp/round26_5596722/`: `measure.py` -> `td_signal.py` -> `fig6e_data.py` -> `fig6e_images.py` -> `extent3d.py` (`run.sh` runs the chain; outputs copied into `figures/v9/assets/acc_20261112/`); numbers in `outputs/figures/v12/FIG6_NUMBERS.md` | `sh run.sh` |

### Extended Data Fig. 1 (code key `ED1`; source `figs_v9` ED1 = `ed_v10_seams.ed1`) - schematic; no data files read.

### Extended Data Fig. 2 (code key `ED7`; `figs_v9` EDM7 = ED12 + ED13 of draft 10, `ed_v10_pieces.py`)

| Panel | Data read | Made by |
|---|---|---|
| a eight steps | `depth_paper_data/p_*.png` (*left out*), `series.json`, `13_depth_0_5_0/item06/piece_outputs.csv` | `Z:\People\Ryoma\DEPTH-paper-data\06_edfig13a_piece_outputs`, `09_schematics`, `13_depth_0_5_0` |
| b piece reports vs truth | `13_depth_0_5_0/item06/piece_outputs.csv` | item 13 (06) |

### Extended Data Fig. 3 (code key `ED8`; `figs_v12.ed8`; `v11/ExtDataFig8` source)

| Panel | Data read | Made by |
|---|---|---|
| a, b synthetic gallery | `depth_paper_data/04/tile*_coords.npz`, `tiles.csv`, `render_only/tiles.csv` (staged), `tile*_image.png` (*left out*) | `Z:\People\Ryoma\DEPTH-paper-data\04_edfig11_synthetic_gallery` |
| c validation curve | `depth_paper_data/08/validation_curve.csv` | `Z:\People\Ryoma\DEPTH-paper-data\08_validation_curve` |

### Extended Data Fig. 4 (code key `ED9`; `figs_v9` ED13 = `ed_v10_pieces.ed13`)

| Panel | Data read | Made by |
|---|---|---|
| a, b per series; in/out of plane | `depth_paper_data/27_testset_on_main/testset_per_section.csv` | `Z:\People\Ryoma\DEPTH-paper-data\27_testset_on_main` |
| c, d ten sections | `13_depth_0_5_0/item12/good*_outlines.npz`, `good_examples.csv`, `27_testset_on_main/good*_pipeline_outlines.npz`, `28_ed4c_deepslice_run1/good*_deepslice_outlines.npz` (DeepSlice run 1), `15_pipeline_overlays/good_examples_pipeline.csv` (staged); `good*_image.png/.jpg` (*left out: DeepSlice test-set pictures*) | items 12/13, 15, 27, 28 |

### Extended Data Fig. 5 (code key `ED10`; `figs_v12._ed10` + `ed_v11_schem.py`)

| Panel | Data read | Made by |
|---|---|---|
| a-d DEPTH-slide | `depth_paper_data/11_slide_model/schematic_slide/slide_model_output.npz`, `training_examples/*.npz` (*left out: slide images with their labels*) | `Z:\People\Ryoma\DEPTH-paper-data\11_slide_model` |

### Extended Data Fig. 6 (code key `ED2`; `figs_v9` EDM2 = ED2 + ED3 of draft 10, `ed_v10_laser.py`, `fig_laser.py`, `fig_laser_ed.py`)

| Panel | Data read (all staged) | Made by (under `fathomscan/`) | Command |
|---|---|---|---|
| b error signal (by the scripts' docstrings) | `benchmark/hl04/map_center_r09c02.csv`, `map_center_after_ref.csv`, `map_center_afternoon.csv` | `experiments/hl04_signal_map.py` | `python hl04_signal_map.py <out.csv> <x_um> <y_um> [lo hi step]` |
| c, h settle from starting heights | `benchmark/hl04/basin_center_r09c02.csv`, `retry_r08c03.csv`, `retry_r18c02.csv` | `experiments/hl04_basin_map.py` | `python hl04_basin_map.py <out.csv> <x> <y> <z list>` |
| d, g referenced on A / last row | `benchmark/hl04/map_r18c05.csv`, `map_r18c05_high.csv`, `surface_reference.json` | `experiments/hl04_signal_map.py`, `set_laser_surface_reference.py` | |
| e, f, i lock survey vs truth | `benchmark/hl04/lock_survey_all.json`, `benchmark/truth_385.json`, `analysis/laser_survey.json`, `lock_history.json`, `benchmark_summary.json` | survey: `experiments/laser_offset_check.py` (its output format; run over all 114 fields as `<out.json>` = `lock_survey_all.json`); truth: `experiments/zstack_truth.py`; `analysis/laser_survey.py`, `lock_history.py`, `benchmark_summary.py`, `benchmark/analyse_focus_benchmark.py` | `python zstack_truth.py <out.json> <positions.json>`; `python laser_survey.py` |

### Extended Data Fig. 7 (code key `ED3`; `figs_v12.ed3`; `ed_v10_routes.py`, `fig2_v10.py`)

| Panel | Data read | Made by | Command |
|---|---|---|---|
| a ablation | `analysis/focus_ablation.json` | `analysis/focus_ablation.py` | `python focus_ablation.py [code root]` |
| b replay vs instrument | `analysis/stats_e3.json`, `tenx_replay.json`, `tenx_replay_step4.json`, `tenx_step_ab.json`, `focus_strategies.json`, `focus_surface.json`, `focus_variogram_slides.json`, `fourx_wholeslide_final.json`, `tenx_replicates_final.json`, `twentyx_replicates_final.json`, `tenx_surface.json`, `twentyx_surface.json`, `tenx_vs120_stacks.json` | as Fig. 5d, e | |

### Extended Data Fig. 8 (code key `ED4`; `figs_v12.ed4`; `ed_v10_seams.py`)

| Panel | Data read | Made by |
|---|---|---|
| seam, six methods, difference | `figures/assets/fig4_crops.npz` (*left out*), `fig4_profiles.json`, `fig4_crops.json` | `fathomscan/analysis/fig4_crops.py` (with the stitchers of Fig. 5h) |

### Extended Data Fig. 9 (code key `ED6`; `figs_v12.ed6`; `ed_v10_routes.py`, `ed_v10_pieces.py`, `fig_h2h.py`, `fig3_v9.py`, `fig_vs120_focus.py`)

| Panel | Data read (staged unless marked) | Made by (under `fathomscan/`) | Command |
|---|---|---|---|
| a brightness across a field | `analysis/headtohead_flat.json`, `headtohead_flat_self.json`, `headtohead_radial.json`, `flats.json`, `basic_flat.json`, `cidre_flat.json` | `analysis/headtohead_flat.py`, `headtohead_flat_self.py`, `headtohead_radial.py` | `python headtohead_flat.py` |
| b four fields meet | `figures/assets/headtohead_examples.npz` (*left out: picture crops*) | `analysis/headtohead_examples.py` | |
| c time per route | `analysis/headtohead_summary.json` | `analysis/headtohead_summary.py`; runs by `experiments/mm_scan.py`, `mm_pair.sh`, `zl_wholeslide.py`, `zl_mda_*.py`, `h2h_modes.sh`, `run_gui_scan.py` | `python headtohead_summary.py` |
| d focus error per route | `analysis/headtohead_summary.json`, `headtohead_seams.json`, `cells_defocus_*.json`, `figures/assets/cells_examples.json` (staged) / `.npz` (*left out*) | `analysis/headtohead_summary.py`, `cells_defocus.py`, `cells_examples.py` | |
| e VS120 like-for-like focus | `analysis/vs120/results/vs120_truth.json`, `analysis/tenx_vs120_stacks.json` (and `focus_likeforlike.json`, written by `figures/fig_vs120_focus.py` itself) | `analysis/vs120/vs120_truth.py`, `analysis/tenx_vs120_stacks.py` | `python fig_vs120_focus.py` (alone: `figures/v12/src/ExtDataFig10e.*`) |

## Supplementary Table 1

| Rows | Numbers from | Made by |
|---|---|---|
| Fig. 5h, Fig. 5i, ED Fig. 9d, Fig. 3c, 3d (incl. the sign test), Fig. 4b, 4c, ED Fig. 4a | `outputs/analysis/fig_stats.json` and `fig_stats_table.md` | `figures/analysis/fig_stats.py` (`python analysis/fig_stats.py`); its inputs are the analysis JSONs above and the DEPTH CSVs in `depth_paper_data/` |
| Fig. 4e (E8, intact and damaged) | `experiments/E8_gt1/e8_distances.json` | `analysis/e8_distances.py` (prints the tests); drawn by `figs_v12.e8_paired` |
| Fig. 5k-m (VS120) | `analysis/vs120/results/fig5j_data.json` | statistics computed in `figures/fig5j_vs120.py` |
| ED Fig. 9e | `analysis/vs120/results/vs120_truth.json`, `analysis/tenx_vs120_stacks.json` | `figures/fig_vs120_focus.py` |

The table text itself is assembled by the text session's manuscript build (`paper/drafts/make_v11.py`, `make_v12.py`,
`v12_text.py`, not staged here: manuscript tooling, not analysis), which inserts `fig_stats_table.md` and adds the
E8 and VS120 rows.

## Numbers in the text

Most other FathomScan numbers in the text come from the JSON outputs staged in `outputs/analysis/` (one per script in
`fathomscan/analysis/`, same name). Older or supporting analyses that are not drawn in any v12 panel (for example
`overlap_seams.py`, `look_montage.py`, `focus_score_eval.py`, `scaling_summary.py`, `current_runs_summary.py`) are
staged with their outputs because the Methods may quote them; each one's docstring says what it measured and when.
Left out from `analysis/`: the six superseded E8 drafts (`fig4_e8_draft.py`, `fig_e8_plane_prelim.py`,
`fig_e8_plane_groups_prelim.py`, `fig_e8_plane_groups_ds_prelim.py`, `fig_e8_plane_groups_ds_r2_prelim.py`,
`fig_e8_plane_groups_ds_r2_tears_prelim.py`) and `score_e8.py` (the earlier E8 design on the alignment package,
replaced by the gt_1 scoring).

## Untraced (no script found that writes the file)

| File | What is known |
|---|---|
| `analysis/vs120/results/fig5j_data.json` (Fig. 5j-m) | Combines `vs120_*.json`, `fs_seams_*.json`, `tenx_wholeslide_20261201.json` and `tenx_vs120_stacks.json`; written on the text PC on 8 Dec 2026 by inline steps; now `analysis/vs120/make_fig5j_data.py`, which reproduces it byte for byte (traced 9 Dec 2026) |
| `analysis/tenx_wholeslide_20261201.json` (Fig. 5g, j) | Its `note` says it was taken from the app's log lines ("total ... from Start") of the four 1 Dec 10x runs in `E:\Ryoma\FathomScan-data\obj10x_dec_runs`; the scans were run by `FathomScan-tmp/obj10x_dec/run_b*.sh` + `run10x_scan.py`; no script writes the JSON |
| `analysis/tenx_step_ab.json` (Fig. 5e, ED Fig. 7b) | 7 Oct 10x verify-step A/B, run by a scratchpad harness `obj10x/ab_step4.sh` (NOTES.md) that no longer exists (scratchpad cleanup) |
| `analysis/tenx_replay_step4.json`, `fourx_wholeslide_final.json`, `twentyx_replicates_final.json` | Format and NOTES.md match `tenx_replay.py`, `fourx_replicates_final.py` and `twentyx_replicates.py` run with an output-name argument; the exact command lines were not kept |
| `figures/v9/assets/timing_20261106/timing_steps.json` (Fig. 6c) | From the six `fig6t1-6` replays of `round14/run.sh` (NOTES.md); the step that gathered their popup times into the JSON was not found |
| `figures/v9/assets/s1_piece_cells.npy` (Figs. 1a, 2a) | No writer found (the other `s1_*` arrays come from `make_fig1_reading.py`) |
| `figures/assets/seam.npz`, `wholeslide_final.npz`, `b{1-4}_slide10x.npz` | Caches written by `figures/make_figures.py` (`np.savez_compressed(cache, ...)`); left out as pictures anyway |
| `C:\FathomScan-tmp\replay_gt1_5596722\slot1\atlas_series.json` | Only slot 1 has one; staged as found |

## Not included

Pictures and raw images (scans, z-stacks, tiles, figure PNGs), files over 50 MB, the experts' results files for E8,
third-party atlas data, instrument settings and run logs, copies of the public FathomScan and DEPTH apps, and older
drafts.

## Paths the scripts expect

Every staged script that names an absolute path, with the path prefixes it names (shortened to five components). `C:/Users/USER/FathomScan-paper` is the paper folder (= this repository's root once `figures/`, `fathomscan/` and `outputs/` are merged); `C:/Users/USER/FathomScan` and `C:/FathomScan-tmp/main-d7bbc3b` are the public FathomScan app; `C:/Users/USER/DEPTH` the public DEPTH; `E:/Ryoma/FathomScan-data` and `D:/FathomScan-data` (its name before 3 Nov 2026) the raw scans; `C:/Users/USER/AppData/Local/Temp/...` scratchpads (gone); `C:/Users/gpurunner` and `C:/Users/rhattori` the GPU PC (VS120 reading) and the text PC.

| Staged script | Absolute paths it names (prefixes) |
|---|---|
| `figures/analysis/e8_map.py` | `C:/Users/USER` |
| `figures/figs_v12.py` | `C:/FathomScan-tmp/v12_panels/CHOICE_RULES.md`<br>`C:/FathomScan-tmp/v12_panels/render`<br>`Z:/People/Ryoma/FathomScan-paper-handoff/` |
| `figures/figs_v12_sources.py` | `C:/FathomScan-tmp/v12_vector_check` |
| `figures/figs_v9_acc.py` | `C:/FathomScan-tmp/replay_nov12` |
| `figures/figs_v9_time.py` | `C:/FathomScan-tmp/round14/run.sh`<br>`C:/FathomScan-tmp/round22/depthtime.py` |
| `fathomscan/analysis/damage_survey.py` | `C:/FathomScan-tmp/remaining/gt_pieces.py` |
| `fathomscan/analysis/focus_variogram_slides.py` | `E:/Ryoma/FathomScan-data/obj10x_dec_runs` |
| `fathomscan/analysis/tenx_vs120_stacks.py` | `E:/Ryoma/FathomScan-data/obj10x_dec_stacks`<br>`E:/Ryoma/FathomScan-data/obj10x_dec_stacks/<slide` |
| `fathomscan/analysis/v12_export_nov25.py` | `C:/FathomScan-tmp/replay_fast1cdt1`<br>`C:/Users/USER` |
| `fathomscan/analysis/v12_fig1c_brain.py` | `C:/Users/USER` |
| `fathomscan/analysis/v12_fig1c_lines.py` | `C:/FathomScan-tmp/fig1c_lines`<br>`C:/FathomScan-tmp/fig1c_lines/<variant`<br>`C:/FathomScan-tmp/replay_nov25_5596722`<br>`C:/FathomScan-tmp/v12_panels/nov25`<br>`C:/Users/USER` |
| `fathomscan/analysis/v12_fig1c_pick.py` | `C:/FathomScan-tmp/replay_fast1c_main`<br>`C:/FathomScan-tmp/replay_runElobe`<br>`C:/FathomScan-tmp/v12_panels/nov25`<br>`C:/FathomScan-tmp/v12_panels/runE`<br>`C:/Users/USER` |
| `fathomscan/analysis/v12_fig1c_runE.py` | `C:/FathomScan-tmp/replay_runElobe`<br>`C:/FathomScan-tmp/v12_panels/runE`<br>`C:/Users/USER` |
| `fathomscan/analysis/v12_render_concept.py` | `C:/Users/USER` |
| `fathomscan/analysis/vs120/fs_seams.py` | `E:/Ryoma/FathomScan-data` |
| `fathomscan/analysis/vs120/vs120_fig.py` | `C:/Users/rhattori/AppData/Local`<br>`Z:/People/Ryoma/FathomScan-paper-handoff/paper` |
| `fathomscan/experiments/current_runs.sh` | `C:/Users/USER/AppData/Local` |
| `fathomscan/experiments/E8_gt1/locate_crops.py` | `C:/FathomScan-tmp/main-d7bbc3b`<br>`C:/FathomScan-tmp/replay_gt1d7bbc3b/slot{k`<br>`C:/Users/USER` |
| `fathomscan/experiments/fig1d_points.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02` |
| `fathomscan/experiments/fig1d_points2.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02` |
| `fathomscan/experiments/fig1d_points3.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02` |
| `fathomscan/experiments/final_batch.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02` |
| `fathomscan/experiments/finish_ab.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/current_2026-10-02/truth_ws_cur_385.log` |
| `fathomscan/experiments/flat_self_scans.sh` | `C:/Users/USER/AppData/Local`<br>`C:/Users/USER`<br>`D:/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03` |
| `fathomscan/experiments/h2h_modes.sh` | `C:/Users/USER/AppData/Local`<br>`C:/Users/USER`<br>`D:/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03` |
| `fathomscan/experiments/r2_batch.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02` |
| `fathomscan/experiments/reg_scan.sh` | `C:/Users/USER/AppData/Local`<br>`C:/Users/USER`<br>`D:/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03` |
| `fathomscan/experiments/speed_ab.sh` | `C:/Users/USER/AppData/Local`<br>`D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02` |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/prep_once.sh` | `C:/FathomScan-tmp/replay_${2:-oct29`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/replay.py` | `C:/Users/USER`<br>`C:/Windows/Fonts` |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/run.sh` | `C:/FathomScan-tmp/replay_${R:-oct29`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/run_replay.sh` | `C:/FathomScan-tmp/replay_${3:-endscan`<br>`C:/FathomScan-tmp/round14`<br>`C:/Users/USER`<br>`D:/FathomScan-data/from_C_ZaberScope/scan_20261020_153221` |
| `fathomscan/FathomScan-tmp/bench_nov26/run.sh` | `C:/Users/USER` |
| `fathomscan/FathomScan-tmp/bench_nov26/run_group_list.sh` | `C:/FathomScan-tmp/repro-fix`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/obj10x_dec/flat_tilt.py` | `C:/FathomScan-tmp/obj10x_dec/flat_tilt_fit.json`<br>`C:/FathomScan-tmp/obj10x_dec_runs/{run`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/obj10x_dec/reach_regions.py` | `C:/FathomScan-tmp/obj10x_dec/reach_regions.json`<br>`C:/Users/USER`<br>`E:/Ryoma/FathomScan-data/tmp_from_C_20261021/brain_fast_oct12` |
| `fathomscan/FathomScan-tmp/obj10x_dec/reach_regions_all.py` | `C:/FathomScan-tmp/obj10x_dec/reach_regions.json`<br>`C:/Users/USER`<br>`E:/Ryoma/FathomScan-data/tmp_from_C_20261021/brain_fast_oct12` |
| `fathomscan/FathomScan-tmp/obj10x_dec/run.sh` | `C:/Users/USER` |
| `fathomscan/FathomScan-tmp/obj10x_dec/seam_steps.py` | `C:/FathomScan-tmp/obj10x_dec_runs/b2_2/scans`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/obj10x_dec/stack_sections.py` | `C:/FathomScan-tmp/obj10x_dec_runs`<br>`C:/FathomScan-tmp/obj10x_dec_stacks/{slide`<br>`C:/Users/USER`<br>`E:/Ryoma/FathomScan-data/obj10x_dec_runs`<br>`E:/Ryoma/FathomScan-data/tmp_from_C_20261021/brain_fast_oct12` |
| `fathomscan/FathomScan-tmp/round26_5596722/extent3d.py` | `C:/FathomScan-tmp/replay_nov12_5596722`<br>`C:/FathomScan-tmp/round26_5596722`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/round26_5596722/fig6e_data.py` | `C:/FathomScan-tmp/round26_5596722`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/round26_5596722/fig6e_images.py` | `C:/FathomScan-tmp/replay_nov12_5596722`<br>`C:/FathomScan-tmp/round26_5596722`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/round26_5596722/measure.py` | `C:/FathomScan-tmp/replay_nov12_5596722`<br>`C:/FathomScan-tmp/round26_5596722/measure`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/round26_5596722/run.sh` | `E:/tmp_tests` |
| `fathomscan/FathomScan-tmp/round26_5596722/td_signal.py` | `C:/FathomScan-tmp/replay_nov12_5596722`<br>`C:/FathomScan-tmp/round26_5596722`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/speed1202/base.sh` | `C:/FathomScan-tmp/replay_fast3b`<br>`C:/FathomScan-tmp/speed-1202`<br>`C:/FathomScan-tmp/src_fast3b` |
| `fathomscan/FathomScan-tmp/speed1202/fast1c.sh` | `C:/FathomScan-tmp/replay_fast1c`<br>`C:/FathomScan-tmp/speed-1202`<br>`C:/FathomScan-tmp/src_fast1c` |
| `fathomscan/FathomScan-tmp/speed1202/gt1.sh` | `C:/FathomScan-tmp/gt_dec02_runs/gt_1/scans`<br>`C:/FathomScan-tmp/replay_gt1${TAG:-`<br>`C:/FathomScan-tmp/speed-1202` |
| `fathomscan/FathomScan-tmp/speed1202/nov12.sh` | `C:/FathomScan-tmp/replay_nov12${TAG:-g`<br>`C:/FathomScan-tmp/speed-1202`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/speed1202/oct29.sh` | `C:/FathomScan-tmp/replay_oct29${TAG:-g`<br>`C:/FathomScan-tmp/speed-1202`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/v12_panels/app_render.py` | `C:/FathomScan-tmp/replay_fast1cdt1`<br>`C:/FathomScan-tmp/v12_panels/app`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/v12_panels/app_render_lobe.py` | `C:/FathomScan-tmp/replay_nov25_5596722`<br>`C:/FathomScan-tmp/v12_panels/app`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/v12_panels/app_render_runE.py` | `C:/FathomScan-tmp/replay_runElobe`<br>`C:/FathomScan-tmp/v12_panels/runE/app`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/v12_panels/runE_fig1c.py` | `C:/FathomScan-tmp/replay_runElobe`<br>`C:/FathomScan-tmp/v12_panels/runE`<br>`C:/Users/USER` |
| `fathomscan/FathomScan-tmp/v12_panels/runE_render_ds.py` | `C:/Users/USER` |
| `fathomscan/figures/v9/assets/timing_20261106/depthtime.py` | `C:/Users/USER` |
| `fathomscan/make_acc_shots.py` | `C:/FathomScan-tmp/replay_nov12`<br>`C:/Users/USER` |
| `fathomscan/make_fig1_placed.py` | `C:/Users/USER` |
| `fathomscan/make_oct29_panels.py` | `C:/Users/USER` |
| `fathomscan/make_oct29_shots.py` | `C:/Users/USER` |

## Every staged script

| Staged file | Bytes | What it says it does (first lines of its docstring/header) |
|---|---|---|
| `fathomscan/analysis/basic_flat.py` | 7,728 | BaSiC against FathomScan's illumination references, on the seams of held-out scans (4 October 2026). <fsbench-venv>/python basic_flat.py BaSiC (Peng et al., Nat. Commun. 2017; basicpy) estimates a fla ... |
| `fathomscan/analysis/benchmark_examples.py` | 3,328 | The same fields as each tool imaged them (385 nm), for Fig. 5d. |
| `fathomscan/analysis/benchmark_summary.py` | 8,868 | The tool benchmark, per run and per field, for Fig. 5, Extended Data and Supplementary Table 3. |
| `fathomscan/analysis/cells_defocus.py` | 9,562 | What a focus error costs downstream: nuclei detected against defocus (4 October 2026). |
| `fathomscan/analysis/cells_defocus_anchor.py` | 2,358 | Recompute each route's expected yield in the saved detector results with the curve anchored at (0, 1) (cells_defocus.py's expected_recall since 2 Dec 2026) - the stored curves and the head-to-head focus errors; no nuclei detected  |
| `fathomscan/analysis/cells_examples.py` | 3,156 | Example crops for Fig. 6a: one window of tissue at four distances from focus, with the nuclei Cellpose finds there (4 October 2026); Cellpose nuclei model at the tuned setting (diameter 12 upsampled px, flow threshold 0.8) and the |
| `fathomscan/analysis/cidre_crop.py` | 2,453 | Fig. 3f's junction under CIDRE's correction (13 Nov 2026): the same four fields, crop and display range as fig4_crops.py's "flat/..." crops (scan e3_B1, 568 nm), the tiles corrected as the CIDRE plugin corrects them, (I - z) / v,  |
| `fathomscan/analysis/cidre_flat.py` | 4,219 | CIDRE against FathomScan's illumination references, on the seams of the held-out scans of basic_flat.py (13 Nov 2026). <fsbench-venv>/python cidre_flat.py CIDRE (Smith et al., Nat. Methods 2015) estim ... |
| `fathomscan/analysis/clamp_check.py` | 4,245 | Does the weak-peak clamp (ScanConfig.focus_smooth_um, smooth_focus) help? (7 Oct 2026) |
| `fathomscan/analysis/current_runs_summary.py` | 7,286 | The released code (85838e1) at its defaults, 2 October 2026 evening: whole slide and time vs area. |
| `fathomscan/analysis/damage_sheet.py` | 1,387 | Contact sheet of the sections damage_survey.py flags for one brain. argv: label out.jpg |
| `fathomscan/analysis/damage_survey.py` | 4,219 | Damaged sections per scanned brain, by the E8 rule: a section is damaged when its tissue lies in >= 2 pieces of >= 2 mm2. Pieces found from the image alone exactly as the gt_1 GT export did (C:/FathomSca |
| `fathomscan/analysis/example_focus.py` | 3,696 | Focus across the example slide (default settings, 108 fields). |
| `fathomscan/analysis/experiments/focus_exp.py` | 7,616 | Does a shorter fine-focus exposure focus as well, and how much faster is it? usage: focus_exp.py <tag> <exposures_us comma list> [reps] Connects through the real window (isolated settings/data, as run ... |
| `fathomscan/analysis/experiments/run_gui_scan.py` | 7,263 | Run one real scan through the real FathomScan window, isolated from the user's own settings and calibration, and report where the time went. |
| `fathomscan/analysis/fig4_crops.py` | 19,588 | Example crops for Fig. 4: one seam as each method places it, and one field junction under each illumination correction (4 October 2026). <fsbench-venv>/python fig4_crops.py Seam (Fig. 4h). The whole-s ... |
| `fathomscan/analysis/flat_before_after.py` | 8,259 | The 4x lamp references before and after the uniform-slide calibration (review figure). python flat_before_after.py Two scans of the same 108-field region minutes apart on 2 October 2026, same code, la ... |
| `fathomscan/analysis/flat_combine.py` | 9,226 | The 4x lamp profile: the uniform slide's shape, the tissue's tilt. python flat_combine.py A uniform slide that has its own gradient cannot fix a profile's linear tilt (the lamp's tilt and the slide's  ... |
| `fathomscan/analysis/flat_residual.py` | 7,115 | FathomScan's residual flat-field error, measured in focus on the tissue, and (optionally) the corrected references. python flat_residual.py <scan A tag> <scan B tag> [install] A and B are whole-slide  ... |
| `fathomscan/analysis/flats.py` | 572 |  |
| `fathomscan/analysis/focus_ablation.py` | 9,412 | Ablation of the focus controller on the saved stacks (4 October 2026). python focus_ablation.py [fathomscan code root] The replay of focus_strategies.py (FathomScan's own AdaptiveFocus state machine a ... |
| `fathomscan/analysis/focus_accuracy.py` | 2,570 | Focus accuracy from the interleaved verify-sweep experiments (2026-09-29). |
| `fathomscan/analysis/focus_effort.py` | 4,422 | Focus effort against accuracy on the whole slide (4 Oct 2026): frames spent focusing per field. |
| `fathomscan/analysis/focus_score_eval.py` | 9,988 | Which focus score should FathomScan's sweeps use? An offline test on saved stacks. |
| `fathomscan/analysis/focus_score_figure.py` | 5,831 | Data for Extended Data Fig. 5 (the focus score), from the saved stacks and the A/B. |
| `fathomscan/analysis/focus_strategies.py` | 9,562 | Focus strategies compared on the saved stacks: accuracy against focus time. |
| `fathomscan/analysis/focus_surface.py` | 10,225 | The in-focus surface of a slide as a random field: why prediction works and maps do not (4 Oct 2026). |
| `fathomscan/analysis/focus_surface_blocks.py` | 5,417 | The in-focus surface below one field step, from the saved 15-ms z-stacks (4 October 2026). |
| `fathomscan/analysis/focus_variogram_slides.py` | 4,078 | Height difference between two fields against their distance, on five slides (5 Dec 2026, for v12 Fig. 5a, b). |
| `fathomscan/analysis/fourx_light_ab.py` | 3,603 | 4x light A/B (8 Oct 2026): 385 nm at 0.12 with 15 ms focus frames (now), at 1.0 with 15 ms (bright) and at 1.0 with 3 ms (fast), on sections 9, 5, 10, 6, 11, each scored against one z-stack truth per section (+/-60 um, 2 um steps, |
| `fathomscan/analysis/fourx_replicates_final.py` | 5,563 | 4x final-code runs (385 at 1.0 x 5 ms, 3 ms focus frames; adapted from the 10x script). 10x: (2026-10-08, refitted 10x, FathomScan f38a6ea + the end-of-scan changes of that evening; adapted from twentyx_replicates.py). Originally: |
| `fathomscan/analysis/fourx_timing_final.py` | 4,074 | 4x timing (from tenx_timing_final.py; 8-9 Oct 2026 final-code runs in obj4x_final). to FIT_MAX fields; the nine-section area (2,277 fields) is reported, not fitted. |
| `fathomscan/analysis/headtohead_examples.py` | 4,886 | The same piece of tissue from each tool's delivered whole-slide image (3 October 2026). |
| `fathomscan/analysis/headtohead_flat.py` | 6,325 | How flat is each delivered whole-slide image across a field? (3 October 2026 head-to-head) |
| `fathomscan/analysis/headtohead_flat_self.py` | 5,398 | FathomScan's own flatness, absolutely: two of its scans on different field grids (3 October 2026). |
| `fathomscan/analysis/headtohead_radial.py` | 7,694 | Brightness against distance from the field centre, per tool and channel (3 October 2026 head-to-head). |
| `fathomscan/analysis/headtohead_seamprofile.py` | 5,117 | Brightness across the seams of each delivered whole-slide image (3 October 2026 head-to-head). |
| `fathomscan/analysis/headtohead_seams.py` | 3,529 | Seam placement in each tool's delivered image, against seam-straddling reference frames. |
| `fathomscan/analysis/headtohead_seams_registered.py` | 2,056 | Put the scan placed by its seams into the head-to-head's seam panel (3 October 2026, evening). |
| `fathomscan/analysis/headtohead_summary.py` | 11,685 | The three tools on one whole slide, 3 October 2026: time and focus per run. |
| `fathomscan/analysis/laser_survey.py` | 2,322 | The HL04 as a reflection autofocus, at every field of the benchmark region. |
| `fathomscan/analysis/laser_vs_neighbours.py` | 3,744 | Predicting a field's focus: from the laser lock, or from its neighbours? |
| `fathomscan/analysis/launcher_af_side_by_side.py` | 23,553 | Zaber Launcher with its HL04 laser autofocus beside FathomScan, on the same tissue. python launcher_af_side_by_side.py A review figure, not yet a manuscript panel. Launcher: Multi-D Acquisition with t ... |
| `fathomscan/analysis/lock_history.py` | 4,025 | Where the reflection lock sat at the central field (r09c02) through 30 September. |
| `fathomscan/analysis/look_montage.py` | 3,732 | Which plane is in focus where the two reference measures disagree? |
| `fathomscan/analysis/overlap_seam_crops.py` | 2,868 | Full-resolution crops of the stitched 385-nm image across seams, 5 % vs 10 % overlap. |
| `fathomscan/analysis/overlap_seams.py` | 5,524 | How thin can the overlap be? Seams of the same region scanned at 5 % and at the 10 % default. python overlap_seams.py For every adjacent pair of each scan (385 nm, the nuclear stain): measured - the p ... |
| `fathomscan/analysis/per_section.py` | 7,593 | The whole-slide results section by section: twelve brain sections as within-slide replicates (4 Oct 2026). |
| `fathomscan/analysis/replicate_summary.py` | 5,982 | The replicate benchmark of 30 Sep 2026 (evening): three FathomScan runs of area1 at release defaults (61b3fb2), scored against a fresh reference. |
| `fathomscan/analysis/scaling_summary.py` | 3,176 | Throughput against region size, and the three image modes (30 Sep 2026, evening). |
| `fathomscan/analysis/seam_geometry.py` | 3,303 | How far stage coordinates alone would misplace neighbouring fields. Every adjacent pair of the example scan (385 nm, the nuclear stain) is measured with FathomScan's own full-resolution pairwise corre ... |
| `fathomscan/analysis/seam_geometry2.py` | 2,309 | Second pass over seam_geometry.json: drop gross false matches, then fit. |
| `fathomscan/analysis/seam_geometry_y.py` | 1,749 | Y seams again, with the pairwise referee's overlap floor at 5 %. stitchcheck.correlate ignores shifts that leave under 10 % of the frame overlapping; this scan's Y seams overlap 8.3 %, so the default  ... |
| `fathomscan/analysis/seam_methods_same_scan.py` | 5,727 | Five ways to place the fields of one scan, scored on the same seams (4 October 2026). |
| `fathomscan/analysis/seam_paired.py` | 1,736 | Paired, seam-by-seam comparison of FathomScan's seam placement with each offline stitcher (10 Oct 2026, for the Fig. 4 claim "outperforms"): on the same 285 seams of seam_methods_same_scan.json, the median of (other - FathomScan)  |
| `fathomscan/analysis/seam_placed_score.py` | 2,450 | Seam placement of a scan placed by its seams, from its layout (3 October 2026). |
| `fathomscan/analysis/seam_truth.py` | 14,355 | Stitching accuracy against seam-straddling reference frames. |
| `fathomscan/analysis/seam_truth_zpair.py` | 16,152 | Stitching accuracy against seam-straddling reference frames - the z-matched version for objectives whose depth of field is shallower than the focus differences between neighbouring fields (10x, 2026-10-06). |
| `fathomscan/analysis/sections.py` | 4,028 | Assign every field of the whole slide to one of its 12 brain sections (4 October 2026). |
| `fathomscan/analysis/shift_pair_tilt.py` | 6,578 | Left-right and top-bottom balance of a lamp profile, from ABBA half-frame shift pairs. python shift_pair_tilt.py <profile dir or 'stored'> [out.json] experiments/shift_pairs.py frames (8 tissue fields ... |
| `fathomscan/analysis/speed_ab_summary.py` | 9,883 | The whole-slide speed changes against the release, on the microscope (2-3 October 2026). |
| `fathomscan/analysis/speed_series_summary.py` | 4,001 | Time against area on the code with the whole-slide speed changes (2-3 October 2026). |
| `fathomscan/analysis/stats_e3.py` | 5,480 | E3: four focus settings on the instrument, interleaved three times (PLAN_v2.md). |
| `fathomscan/analysis/stats_existing.py` | 9,651 | Statistics for the comparisons already measured on the benchmark slide. |
| `fathomscan/analysis/stitched_examples.py` | 4,062 | Stitched outputs compared: FathomScan's own vs Fiji's from the tools' tiles (385 nm). |
| `fathomscan/analysis/supp_tables.py` | 5,401 | Supplementary Tables 4-6 as Markdown, from the analysis outputs. |
| `fathomscan/analysis/tenx_replay.py` | 8,631 | The 10x digital twin (7 Oct 2026): FathomScan's own focus code replayed on saved 10x z-stacks. |
| `fathomscan/analysis/tenx_replicates.py` | 4,762 | 10x replicates of section 8 (2026-10-06, final code 815f269): focus error per run against each run's own 1-um z-stack truth (truth = mean of the Brenner and FathomScan-score peaks), pooled with a bootstrap over fields, the worst f |
| `fathomscan/analysis/tenx_replicates_final.py` | 5,489 | 10x final-code runs (2026-10-08, refitted 10x, FathomScan f38a6ea + the end-of-scan changes of that evening; adapted from twentyx_replicates.py). Originally: 20x/0.75 runs (2026-10-07, default 20x focus profile, installed 20x cali |
| `fathomscan/analysis/tenx_surface.py` | 7,111 | The in-focus surface at 10x, measured (6 Oct 2026): tests focus_surface.py's extrapolation. |
| `fathomscan/analysis/tenx_timing_final.py` | 3,761 | 10x timing (adapted from twentyx_timing.py; 8-9 Oct 2026 final-code runs, E:\Ryoma\FathomScan-data\obj10x_final). Originally - 20x timing: Start to stitched images against fields and area, from run logs. Lines fitted to the scans  |
| `fathomscan/analysis/tenx_vs120_stacks.py` | 5,448 | FathomScan's focus at 10x on the VS120 comparison slides (1 Dec 2026): each stacked field's scanned height against its z-stack truth. |
| `fathomscan/analysis/tier_errors.py` | 3,666 | FathomScan's focus error, split by the tier that set each field. |
| `fathomscan/analysis/twentyx_replay.py` | 10,098 | The 20x digital twin (7 Oct 2026): tenx_replay.py for the 20x/0.75 objective (0.5 um planes, DOF +/-0.66 um). Planes are read on demand (an LRU of a few hundred) - the stacks do not fit in memory. Extra strategies: the 10x setting |
| `fathomscan/analysis/twentyx_replicates.py` | 5,317 | 20x/0.75 runs (2026-10-07, default 20x focus profile, installed 20x calibration and flats) against 0.5-um z-stack truths (+/-25 um, 3 ms, bin 2; truth = mean of the Brenner and FathomScan-score peaks), one truth per section on a c |
| `fathomscan/analysis/twentyx_same_place.py` | 2,522 | Where Fig. 1e's square (section 8, hippocampus; stage 15900, 66500 um with the slide in slot 1) lies in the 20x scan of 8 Oct 2026 (slide moved to slot 3): the 10x square found in the 20x mosaic by cross-correlation. |
| `fathomscan/analysis/twentyx_surface.py` | 7,755 | The in-focus surface at 20x/0.75, measured (7 Oct 2026) - tenx_surface.py for the 20x campaign. |
| `fathomscan/analysis/twentyx_timing.py` | 4,360 | 20x timing: Start to stitched images against fields and area, from run logs. Lines fitted to the scans of up to FIT_MAX fields; the nine-section area (2,277 fields) is reported, not fitted. |
| `fathomscan/analysis/uniform_flat.py` | 11,682 | The 4x lamp profile from the uniform slide, against the stored references. python uniform_flat.py [out dir] Frames: experiments/uniform_capture.py on 2 October 2026, 25 defocused (-800 um) positions o ... |
| `fathomscan/analysis/uniform_shift_fit.py` | 9,837 | The uniform slide's profile, its tilt fixed by half-frame shifts on the same slide. python uniform_shift_fit.py analysis/uniform_flat.py measures the profile's shape on the uniform slide, but a slide  ... |
| `fathomscan/analysis/uniformcal_check.py` | 5,360 | fathomscan.uniformcal (the joint lamp + slide solve) on the 2 October uniform-slide frames. python uniformcal_check.py Two independent sets, both defocused -800 um: flat_main (25 positions on a 2-mm g ... |
| `fathomscan/analysis/v12_export_nov25.py` | 1,995 | Draft 12 (4 Dec 2026), new Figs. 1a and 4d: every section of the 25 Nov brain (fast_1c run, replayed on FathomScan 21dfb60, C:/FathomScan-tmp/replay_fast1cdt1) cut from the slide as it lies - DAPI, 10 ... |
| `fathomscan/analysis/v12_fig1c_brain.py` | 10,493 | Fig. 1c schematics (6 Dec 2026): the atlas's own brain, rendered from its annotation volume (Kim unified atlas in Allen CCFv3 space, bulb-front, 25 um), oblique, anterior to the left, soft grey with a ... |
| `fathomscan/analysis/v12_fig1c_lines.py` | 5,238 | Fig. 1c, area boundaries that read at the printed size (6 Dec 2026): the two sections of v12_fig1c_pick.py redrawn with the inner boundaries in the row's colour, opaque, thinner than the outer outline ... |
| `fathomscan/analysis/v12_fig1c_pick.py` | 4,957 | Fig. 1c (4 Dec 2026): the section of steps 4-5 (run E, slide 2, AP 6.0 mm), DeepSlice's single plane and DEPTH's placement, both at 10 um per pixel on white, on canvases of one size and scale, wide en ... |
| `fathomscan/analysis/v12_fig1c_runE.py` | 4,720 | Fig. 1c (4 Dec 2026): the section of steps 4-5 (run E, slide 2, AP 6.0 mm), DeepSlice's single plane and DEPTH's placement, both at 10 um per pixel on white, on canvases of one size and scale, wide en ... |
| `fathomscan/analysis/v12_render_concept.py` | 5,059 | Draft 12 (4 Dec 2026), new Figs. 1a and 4d: sections of the 25 Nov brain as they lie (v12_export_nov25.py), each drawn twice with the atlas over it: the single plane DeepSlice gives the image (DeepSli ... |
| `fathomscan/analysis/vs120/fs_seams.py` | 18,662 | The VS120's two seam measures (vs120_seams.py) run on FathomScan's delivered 10x images of the same slides (B1-B4, 1 Dec 2026; runs b1_full, b2_full2, b3_full3, b4_full5) and on FathomScan's own z-stacks of three sections per slid |
| `fathomscan/analysis/vs120/fs_seams_summarize.py` | 3,102 |  |
| `fathomscan/analysis/vs120/jobs_half.txt` | 979 |  |
| `fathomscan/analysis/vs120/README.md` | 3,733 |  |
| `fathomscan/analysis/vs120/vs120_common.py` | 2,065 | Shared helpers for the VS120 scoring (runs on gpu10 in vs120-venv). |
| `fathomscan/analysis/vs120/vs120_fig.py` | 4,206 |  |
| `fathomscan/analysis/vs120/vs120_focus.py` | 6,436 | VS120 focus at 10x on the four comparison slides: each block of each z-stacked section, the height its automatic scan imaged it at against the stack's truth. |
| `fathomscan/analysis/vs120/vs120_locate.py` | 2,355 | Locate each VS120 z-stack within its slide's automatic scan (both half resolution, DAPI) and save previews. Coarse: NCC at 1/8 of half resolution of the stack's sharpest plane over the scan. Writes WORK/locate.json and WORK/previe |
| `fathomscan/analysis/vs120/vs120_seamgrid.py` | 2,647 | Tile layout of a VS120 scan from its residual shading: fold the high-passed log-intensity profiles at the tile period and find the step. Writes WORK/grid_<S>.json with the folded profiles, refined periods and phases, and per-band  |
| `fathomscan/analysis/vs120/vs120_seams.py` | 8,631 | Seams in the VS120's delivered 10x scans (half resolution, 1.29 um/px). |
| `fathomscan/analysis/vs120/vs120_sharp.py` | 6,136 | VS120 focus at 10x by sharpness reached: for each tissue block of each z-stacked section, the Brenner sharpness of the automatic scan's image over the best in the same block's z-stack (both half resolution, 1.29 um/px, DAPI 3 ms;  |
| `fathomscan/analysis/vs120/vs120_truth.py` | 3,246 | VS120 focus error, like-for-like with FathomScan's (tenx_vs120_stacks.py), for an Extended Data Fig. 10d-style panel. |
| `fathomscan/analysis/vs120/vs120_ygrid_tissue.py` | 2,102 | Tile rows of a VS120 scan from the brightness step on tissue (568 nm): profile over rows of the mean log ratio across each row boundary, folded at the period; for slides whose background shading is too faint for vs120_seamgrid. Up |
| `fathomscan/analysis/vs120/vsiexport.py` | 2,459 |  |
| `fathomscan/analysis/vs120/vsimeta.py` | 2,743 |  |
| `fathomscan/analysis/wholeslide_side_by_side.py` | 17,540 | The whole slide: FathomScan beside Zaber Launcher with its HL04 autofocus. python wholeslide_side_by_side.py A review figure, not yet a manuscript panel. Both tools imaged the same 168 fields (8 x 21) ... |
| `fathomscan/benchmark/analyse_focus_benchmark.py` | 5,531 | Every benchmark run, scored against the reference z-stacks. Per field: z error = the height a run imaged the field at minus the reference best plane (per metric), and a quality index Q = the metric on ... |
| `fathomscan/experiments/ab_focus_runs.sh` | 1,930 | Focus-score A/B, 30 Sep 2026 late evening, same slide, area1, defaults, the user's calibration of that day (unchanged): release 61b3fb2 (median of per- |
| `fathomscan/experiments/apply_lattice_calibration.py` | 2,615 | Measure the stage-to-image lattice on finished scans and write it to the user's calibration - what Check geometry's Apply does, from several scans. |
| `fathomscan/experiments/ashlar_register.py` | 3,984 | ASHLAR on a FathomScan scan's raw tiles (4 October 2026), for Fig. 4d,e. |
| `fathomscan/experiments/bigstitcher_register.py` | 7,317 | BigStitcher on a FathomScan scan's raw tiles (4 October 2026), for Fig. 4d,e. python bigstitcher_register.py <area dir> BigStitcher (Hörl et al., Nat. Methods 2019; Fiji update site BigStitcher) is ru ... |
| `fathomscan/experiments/calibration_check.sh` | 1,336 | After the lattice calibration was applied (apply_lattice_calibration.py): one scan of area1 with the development tree and the corrected calibration, |
| `fathomscan/experiments/camera_state.py` | 2,264 | Print the camera's trigger/exposure state and each node's access mode. |
| `fathomscan/experiments/cdp.py` | 6,998 | A minimal Chrome DevTools Protocol client (standard library only). |
| `fathomscan/experiments/cidre/CidreRun.java` | 1,474 |  |
| `fathomscan/experiments/cidre/README.md` | 798 |  |
| `fathomscan/experiments/current_runs.sh` | 1,718 | 2 October 2026 evening, the released code (85838e1) at its defaults, same brain-section slide: the whole slide twice (the docs/manuscript showcase and E5's full-slide throughput), then the |
| `fathomscan/experiments/e3_focus_settings.sh` | 2,236 | E3 (PLAN_v2.md): the focus operating point, on the instrument. Release a60b176, the corrected calibration, the benchmark region (108 fields), four arms interleaved |
| `fathomscan/experiments/e3b_focus_settings.sh` | 2,210 | E3, resumed (PLAN_v2.md). Cycle 1 of A, B, C ran at 20:09-20:14 and never used the laser; the first D run and the second cycle locked on an HL04 reference that no longer sits on the |
| `fathomscan/experiments/E8_gt1/locate_crops.py` | 2,475 |  |
| `fathomscan/experiments/fig1d_points.sh` | 1,922 | More points for Fig. 1d (time against area), 4 Oct 2026: the spd_size series of speed_ab.sh filled in - 2, 6, 20, 28, 60, 84, 133 and 144 fields (regions centred as the series, 5 % |
| `fathomscan/experiments/fig1d_points2.sh` | 1,917 | fig1d_points.sh resumed, 4 Oct 2026: C: filled during spd_size84_a (code_new keeps raw tiles even with tiles=0; fig1d_points.sh had left out final_batch.sh's tile cleanup). Same regions and |
| `fathomscan/experiments/fig1d_points3.sh` | 1,790 | fig1d_points.sh, last part (fig1d_points3.sh), 4 Oct 2026: C: filled during spd_size84_a (code_new keeps raw tiles even with tiles=0; fig1d_points.sh had left out final_batch.sh's tile cleanup). Same  ... |
| `fathomscan/experiments/fiji_register_only.py` | 2,821 | Fiji's registration of a FathomScan scan's tiles, without fusing (3-4 October 2026). python fiji_register_only.py <area dir> [channel=385] Grid/Collection stitching as fiji_stitch.py runs it (stage po ... |
| `fathomscan/experiments/fiji_stitch.py` | 5,642 | Stitch a tile set offline with Fiji, as a Micro-Manager user would, and time it. python fiji_stitch.py <tiles_dir> <out_dir> [stage] `stage`: place every tile at its stage position, with no overlap co ... |
| `fathomscan/experiments/final_batch.sh` | 2,932 | The figure's whole-slide scans on the final code (focus/laser speed changes + per-band flush without the interpreter lock), 3 Oct 2026: O N N N O N N N O N N N N (O = release 85838e1, |
| `fathomscan/experiments/finish_ab.sh` | 1,153 | Why the stitched files now take 4-19 s after the last field (3-4 s this morning): the 108-field region, code before the stitch changes of 2 Oct (dbab3a9) against the |
| `fathomscan/experiments/flat_check_runs.sh` | 1,318 | The new 4x lamp references against the old, on the tissue slide (2 October 2026): the same 108-field region, the same code (working copy), laser off, focus put at |
| `fathomscan/experiments/flat_self_scans.sh` | 1,571 | FathomScan's residual flat-field error measured in focus on the tissue (3 Oct 2026): the whole slide at the default grid (A) and at 25% overlap (B: steps 0.55 mm shorter in X, 0.47 mm in Y, so a point ... |
| `fathomscan/experiments/h2h_modes.sh` | 2,361 | FathomScan's focus modes on the whole slide, 3 Oct 2026 (after the head-to-head): what the trust tier costs in accuracy for the time it saves. Interleaved N F T N F T: |
| `fathomscan/experiments/hl04_basin_map.py` | 2,972 | Where does one HL04 'focus once' settle, from each starting height? |
| `fathomscan/experiments/hl04_objective.py` | 1,044 | Read (and optionally set) the HL04's objective parameters. |
| `fathomscan/experiments/hl04_params.py` | 1,218 | Print the HL04's objective parameters and state (read-only). |
| `fathomscan/experiments/hl04_set_mag.py` | 1,107 | Set the HL04 objective-1 magnification, keeping every other parameter. |
| `fathomscan/experiments/hl04_signal_map.py` | 4,242 | Map the HL04's focus-error signal against focus height at one field. |
| `fathomscan/experiments/hw_field_check.py` | 4,223 | Is the benchmark slide still where the ground truth was measured? python hw_field_check.py <out_dir> [move=1] Reports the stage, focus and autofocus state (read-only), then - only if the focus axis is ... |
| `fathomscan/experiments/laser_capture.py` | 1,068 | Where does the HL04's focus_once leave focus, from a range of starting offsets? |
| `fathomscan/experiments/laser_drift.py` | 2,840 | Does the HL04's error signal drift while its laser warms up? |
| `fathomscan/experiments/laser_offset_check.py` | 2,634 | Laser lock + fixed offset at chosen fields, against the ground truth. python laser_offset_check.py <out.json> <start_um> <offset_um> r,c [r,c ...] At each field: focus to start_um (below the reflectio ... |
| `fathomscan/experiments/laser_switch_server.py` | 1,978 | Switch the HL04 laser for another process, over a local socket. |
| `fathomscan/experiments/laser_warmup.py` | 4,668 | How long after switching the HL04 laser on can the autofocus be trusted? python laser_warmup.py <out.json> [fields=r05c03,r06c00,r06c01,r06c03,r09c02] [waits=0.3,0.6,1.0,2.0] [repeats=3] Two measureme ... |
| `fathomscan/experiments/lda_tracking_settings.py` | 1,280 | Read (only) the focus axis's autofocus-tracking settings and the HL04 state. |
| `fathomscan/experiments/line_probe.py` | 1,945 | Which camera line does the X-LCA4's digital output 1 drive, and which way? |
| `fathomscan/experiments/mist_assemble_more.py` | 2,411 | Time MIST assembling the 473- and 568-nm channels from its own 385-nm global positions (4 Oct 2026), so MIST's time to a three-channel stitched image can be set beside the others. Fused files deleted. |
| `fathomscan/experiments/mist_register.py` | 4,039 | MIST on a FathomScan scan's raw tiles (4 October 2026), for Fig. 4d,e. python mist_register.py <area dir> [rows=21 cols=8] MIST (Chalfoun et al., Sci. Rep. 2017; Fiji plugin from the NIST-ISG-MIST upd ... |
| `fathomscan/experiments/mm_export.py` | 2,333 | Export a Micro-Manager (NDTiff) benchmark dataset to plain TIFF + records. |
| `fathomscan/experiments/mm_pair.sh` | 2,175 | Micro-Manager, laser on vs laser off during exposures, back to back, each run prepared the same way: reference the HL04 on reflection A at the central field |
| `fathomscan/experiments/mm_scan.py` | 3,049 | The benchmark scan in Micro-Manager, as Zaber provides it for the Nucleus. mmenv\Scripts\python mm_scan.py <positions.json> <out_dir> Micro-Manager 2.0.3 (nightly 2026-09-28; MMCore 12.5.0) with its Z ... |
| `fathomscan/experiments/mm_scan_offset.py` | 7,456 | The benchmark scan in Micro-Manager with the HL04 set up as a reflection autofocus. mmenv\Scripts\python mm_scan_offset.py <positions.json> <out_dir> [start_um=23780] [offset_um=377.3] [laser_off=1] [ ... |
| `fathomscan/experiments/r2_batch.sh` | 1,935 | Speed round 2 (3 Oct 2026): the verify decision no longer waits on specimen checks, and a pre-positioned field starts its sweep without moving again. Whole slides P N N N P N N N P N N N N |
| `fathomscan/experiments/reg_scan.sh` | 1,579 | Seam registration on the microscope, 3 Oct 2026: one whole-slide FathomScan run with the registration code (seamwarp.measure_rigid / solve_positions, streamed through stream.BandGate), |
| `fathomscan/experiments/replicate_positions.py` | 2,169 | Reference z-stack positions for the replicate benchmark (30 Sep 2026, evening). |
| `fathomscan/experiments/replicate_truth.sh` | 1,143 | Replicate benchmark, 30 Sep 2026 evening: after rep1-rep3 (run_gui_scan.py at release 61b3fb2 defaults), build the reference positions, stack every field |
| `fathomscan/experiments/run_gui_scan.py` | 13,265 | Run one real scan through the real FathomScan window, isolated from the user's own settings and calibration, and report where the time went. |
| `fathomscan/experiments/scaling_runs.sh` | 1,416 | Throughput scaling, 30 Sep 2026 evening, same slide, release 61b3fb2 defaults. Nested regions centred in area1 (edges in stage um; field counts checked with |
| `fathomscan/experiments/seam_reference.py` | 6,329 | Seam-straddling reference frames: ground truth for stitching. python seam_reference.py <scan area folder> <out dir> [channel=385] [exp_us=<scan's>] For every seam of a finished FathomScan scan (each p ... |
| `fathomscan/experiments/set_laser_reference.py` | 2,078 | Give the HL04 a clean reference on the tissue, as a user of laser-only autofocus would. |
| `fathomscan/experiments/set_laser_surface_reference.py` | 4,446 | Reference the HL04 on the reflection it locks onto, and measure the offset to the tissue. |
| `fathomscan/experiments/shift_pairs.py` | 6,600 | Half-frame shift pairs on tissue: the lamp's left-right and top-bottom balance. python shift_pairs.py <out dir> <fields.json> [n=8] [exp=385:4000,473:10000,568:20000] [dz=0] [paired_dark=568] For each ... |
| `fathomscan/experiments/slide_survey.py` | 5,451 | Find the slide on the stage: frames along lines, at the current focus. python slide_survey.py <out dir> <line> [<line> ...] [exp_us=1000] [channel=385] <line>: "x:<x0>,<x1>,<step>@<y>" (along X at fix ... |
| `fathomscan/experiments/speed_ab.sh` | 3,271 | Whole-slide speed changes (image seed at the grid's middle, no laser relight after a field with nothing to focus on, 3-s cap on mid-scan locks) against the release, 2-3 Oct 2026: |
| `fathomscan/experiments/trigger_test.py` | 3,329 | Does a pulse on the X-LCA4's digital output 1 trigger the camera? |
| `fathomscan/experiments/uniform_capture.py` | 8,335 | Frames of the uniform (flat-field) slide: positions x focus offsets x channels. python uniform_capture.py <out dir> <positions> [dz=0] [exp=385:1000,473:1000,568:1000] [repeats=1] [save=1] [channels=3 ... |
| `fathomscan/experiments/uniform_probe.py` | 5,674 | Find the uniform (flat-field) slide on the stage: short frames along a line. python uniform_probe.py <out dir> x0,x1,step y [exp_us=1000] [channels=385,473,568] At each stage position (Z left where it ... |
| `fathomscan/experiments/zl_log.py` | 4,914 | Read Zaber Launcher's device log (zmlLogs) for one Multi-D Acquisition run. |
| `fathomscan/experiments/zl_mda_config.py` | 4,999 | Set up Zaber Launcher's Multi-D Acquisition for the benchmark grid. Same 114 fields as the FathomScan and Micro-Manager runs: grid from the centre of field r00c00, 6 columns x 19 rows at the real-fiel ... |
| `fathomscan/experiments/zl_mda_reset.py` | 2,577 | Put Zaber Launcher's Multi-D Acquisition form back as it was before the benchmark. |
| `fathomscan/experiments/zl_mda_run.py` | 12,452 | Run Zaber Launcher's Multi-D Acquisition and record what the camera sees. python zl_mda_run.py <out_dir> [n=342] [timeout_s=1500] Zaber Launcher does not grab images: its MDA pulses the X-LCA4's digit ... |
| `fathomscan/experiments/zl_order.py` | 1,827 | Put Zaber Launcher's MDA 'Presets' dimension innermost (after Focus). |
| `fathomscan/experiments/zl_presets.py` | 6,166 | Create the benchmark's three channel presets in Zaber Launcher's Microscope app. |
| `fathomscan/experiments/zl_presets_delete.py` | 1,208 | Delete every preset in Zaber Launcher's Microscope app (Presets dialog), and save. |
| `fathomscan/experiments/zl_wholeslide.py` | 7,411 | Zaber Launcher's Multi-D Acquisition over a whole slide, one row segment at a time. |
| `fathomscan/experiments/zstack_truth.py` | 7,408 | Ground-truth focus: a z-stack at every field of a scan's grid. python zstack_truth.py <out.json> <positions.json> [half=30] [step=2] [channel=385] [exp_us=5000] [save=1] positions.json is a list of {" ... |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/make_replay_copy.py` | 1,309 | A replay copy of a whole-brain scan as it stood when placing began: stitched images hard-linked (never written by the atlas), the slides' preparation (atlas_cache files older than `cutoff`) copied, no registration. argv: scan dir, |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/prep_once.sh` | 773 | fresh replay copy + atlasprep (timed), then the prepared cache's file list saved for reset.sh |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/replay.py` | 22,058 | Replay the after-scan atlas registration of a whole-brain scan, as the main window runs it when a scan ends: open the atlas window on every slide, place them (DEPTH, faces, snap), rebuild the brain in ... |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/run.sh` | 1,087 | reset to prepared, then replay placing -> 3D. $1 label; env passed through |
| `fathomscan/FathomScan-data/FathomScan-tmp_from_C_20261208/round14/run_replay.sh` | 1,481 | a fresh replay copy of a whole-brain scan (no cache), its slides prepared by the current code as during a scan (atlasprep), then the after-scan replay. $1 label, $2 the scan folder, $3 the copy's name |
| `fathomscan/FathomScan-tmp/bench_nov26/guard4x.py` | 3,095 | Focus guard for harness runs at 4x (rewritten 22 Oct 2026: the 8-19 Oct original was lost from the Temp scratch). |
| `fathomscan/FathomScan-tmp/bench_nov26/run.sh` | 1,101 | 26 Nov 2026: the 25 Nov brain (benchmark candidate) rescanned on main 9cccd00 - one click, 5/100/200 ms, laser off. Auto focus first on slide 1's largest section (xy0; the one click's own AF-first, la ... |
| `fathomscan/FathomScan-tmp/bench_nov26/run2b.sh` | 240 | 30 Nov 2026: runs 2 and 3 again at 4/10/20 ms (27 Nov's were slowed by C: filling), main 7b84819, AF-first as before. |
| `fathomscan/FathomScan-tmp/bench_nov26/run3.sh` | 307 | 27 Nov 2026: three repeat one-click runs on the 25 Nov brain at 4/10/20 ms (the paper's speed exposures), main 9cccd00, each from Auto focus on slide 1's largest section (as nov26_2). |
| `fathomscan/FathomScan-tmp/bench_nov26/run4x_scan.py` | 37,212 | 10x version of FathomScan-paper/experiments/run_gui_scan.py (2026-10-06): one real scan through the real FathomScan window, isolated from the user's settings and calibration, under guard4x (focus never above GUARD_Z_MAX, no laser, |
| `fathomscan/FathomScan-tmp/bench_nov26/run_group_list.sh` | 949 |  |
| `fathomscan/FathomScan-tmp/obj10x_dec/flat_tilt.py` | 3,730 | Fit a linear tilt correction to the installed 10x flats from a scan's tile overlaps (1 Dec 2026), and score scans with old / corrected flats. Corrected image = raw / (flat * C), C = exp(ax*(x/w-0.5) + ... |
| `fathomscan/FathomScan-tmp/obj10x_dec/guard10x.py` | 2,581 | 10x guard (1 Dec 2026; the October guard10x was lost to Temp cleanup): guard4x's focus rules (no homing, no laser, focus clipped at GUARD_Z_MAX - here the saved 10x closest focus 24480 um) plus the stage's reach: Y never above Y_M |
| `fathomscan/FathomScan-tmp/obj10x_dec/guard4x.py` | 3,095 | Focus guard for harness runs at 4x (rewritten 22 Oct 2026: the 8-19 Oct original was lost from the Temp scratch). |
| `fathomscan/FathomScan-tmp/obj10x_dec/reach_regions.py` | 2,855 | B2/B3 (12 Oct scan slots 2, 3): each section's stage box (from the 4x tile positions), and which lie wholly within the 10x's reach (Y <= 66570 um less half a 10x field and a margin). 1 Dec 2026. |
| `fathomscan/FathomScan-tmp/obj10x_dec/reach_regions_all.py` | 2,861 | B2/B3 (12 Oct scan slots 2, 3): each section's stage box (from the 4x tile positions), and which lie wholly within the 10x's reach (Y <= 66570 um less half a 10x field and a margin). 1 Dec 2026. |
| `fathomscan/FathomScan-tmp/obj10x_dec/run.sh` | 1,051 | 1 Dec 2026: B2 (slot 2) and B3 (slot 3) at 10x over the VS120 rectangles (Oct positions + 0.5 mm on 3 sides, top at the reach line), 3/10/20 ms full LED, focus frames 3 ms, laser off, no atlas. Guard: ... |
| `fathomscan/FathomScan-tmp/obj10x_dec/run10x_scan.py` | 38,569 | 10x version of FathomScan-paper/experiments/run_gui_scan.py (2026-10-06): one real scan through the real FathomScan window, isolated from the user's settings and calibration, under guard4x (focus never above GUARD_Z_MAX, no laser, |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b1b2.sh` | 568 | 1 Dec 2026: B1 (slot 2) and B2 (slot 3), whole tissue area at 10x, corrected flats, 3/10/20 ms; B1 focused 24093.5 |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b2_2.sh` | 364 | 1 Dec 2026: B2 (slot 3) again, its rectangle 2 mm longer at the holder end (the b2_full scan cut its end row) |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b3b4.sh` | 455 | 1 Dec 2026: B3 (slot 2) and B4 (slot 3), whole tissue area at 10x (the holder's high-Y clamp removed by the user: guard Y <= 72600 for these runs), 3/10/20 ms full LED, focus frames 3 ms. B3 hand-focused at 24141.6. |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b3b4_2.sh` | 457 | 1 Dec 2026: B3 (slot 2) and B4 (slot 3), whole tissue area at 10x (the holder's high-Y clamp removed by the user: guard Y <= 72600 for these runs), 3/10/20 ms full LED, focus frames 3 ms. B3 hand-focused at 24141.6. |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b3b4_final.sh` | 1,076 | 1 Dec 2026, last round: B3 (slot 2) rescanned out to the coverslip end (ceiling 74500 for it, user OK'd), B4 (slot 3) rescanned in this seating, then z-stacks over both slides' three red sections. B3  ... |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b4_3.sh` | 252 |  |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_b4_final.sh` | 571 | B4 (slot 3) in this seating; the guard's ceiling 74500 only because the stage starts at Y 73654 (B3's last row) |
| `fathomscan/FathomScan-tmp/obj10x_dec/run_each.sh` | 316 | B2 and B3 each from its own focus height (1 Dec 2026: B2 reseated and hand-focused at 24099.1; B3 at 24132.0) |
| `fathomscan/FathomScan-tmp/obj10x_dec/seam_steps.py` | 2,594 | B2 10x scan (b2_2): brightness step across every tile overlap, per channel - raw tiles, and raw / installed 10x flat. Step = log(median of tile A's overlap / median of tile B's overlap), tissue overla ... |
| `fathomscan/FathomScan-tmp/obj10x_dec/stack_sections.py` | 8,337 | Focus ground truth for the VS120 comparison (1 Dec 2026): z-stacks at 10x over the three red sections of one slide. python stack_sections.py <B1..B4> <slot 2/3> <our 10x run tag> [sections=1,2,3] [hal ... |
| `fathomscan/FathomScan-tmp/round26_5596722/extent3d.py` | 7,176 | The injection in 3D (12 Nov brain): the series rebuilt in the atlas's space (25 um, nearest section), tdTomato as signal over each section's unlabelled tissue (fig6e.json's bases) - 1; the voxels abov ... |
| `fathomscan/FathomScan-tmp/round26_5596722/fig6e_data.py` | 5,097 | Fig. 6e data, 12 Nov brain (AAV-tdTomato into ACC): tdTomato signal per area and hemisphere, and along AP in the injected areas. Signal = red (each slide's glass off) over its section's unlabelled tis ... |
| `fathomscan/FathomScan-tmp/round26_5596722/fig6e_images.py` | 4,297 | Fig. 6e images: three sections of the 12 Nov brain, tdTomato (red, over the section's own background: 0 at it, full at SAT times above it) over DAPI (grey-blue), the atlas's outlines as registered. Sa ... |
| `fathomscan/FathomScan-tmp/round26_5596722/measure.py` | 1,737 | Fig. 6e: the 29 Oct brain (replay_nov12, registered by a8e3cfa) measured as the app's defaults: nuclei in 385 (DAPI), each scored positive in 568 (Ai236 ChroME2s-oScarlet) and 473 (jGCaMP8s); per regi ... |
| `fathomscan/FathomScan-tmp/round26_5596722/run.sh` | 347 |  |
| `fathomscan/FathomScan-tmp/round26_5596722/td_signal.py` | 3,659 | Fig. 6e (12 Nov brain, AAV-tdTomato in ACC): per area and hemisphere, tdTomato signal = red/DAPI (each slide's glass taken off both) over its slide's unlabelled tissue (the area-weighted median of red ... |
| `fathomscan/FathomScan-tmp/speed1202/base.sh` | 793 | replay fast_3b's after-scan (ENDSCAN) on code $CODE; label $1 |
| `fathomscan/FathomScan-tmp/speed1202/fast1c.sh` | 793 | replay fast_3b's after-scan (ENDSCAN) on code $CODE; label $1 |
| `fathomscan/FathomScan-tmp/speed1202/gt1.sh` | 833 | replay fast_3b's after-scan (ENDSCAN) on code $CODE; label $1 |
| `fathomscan/FathomScan-tmp/speed1202/nov12.sh` | 830 | replay fast_3b's after-scan (ENDSCAN) on code $CODE; label $1 |
| `fathomscan/FathomScan-tmp/speed1202/oct29.sh` | 830 | replay fast_3b's after-scan (ENDSCAN) on code $CODE; label $1 |
| `fathomscan/FathomScan-tmp/v12_panels/app_render.py` | 2,104 | The same sections as FathomScan 21dfb60 placed them in the app's replay (replay_fast1cdt1): DEPTH's pose inside FathomScan (unsnapped) and the final placement with the outline fit, drawn as make_oct29 ... |
| `fathomscan/FathomScan-tmp/v12_panels/app_render_lobe.py` | 2,108 | The same sections as FathomScan 21dfb60 placed them in the app's replay (replay_fast1cdt1): DEPTH's pose inside FathomScan (unsnapped) and the final placement with the outline fit, drawn as make_oct29 ... |
| `fathomscan/FathomScan-tmp/v12_panels/app_render_runE.py` | 2,108 | The same sections as FathomScan 21dfb60 placed them in the app's replay (replay_fast1cdt1): DEPTH's pose inside FathomScan (unsnapped) and the final placement with the outline fit, drawn as make_oct29 ... |
| `fathomscan/FathomScan-tmp/v12_panels/CHOICE_RULES.md` | 1,425 |  |
| `fathomscan/FathomScan-tmp/v12_panels/depth_run.py` | 814 |  |
| `fathomscan/FathomScan-tmp/v12_panels/ds_run.py` | 379 |  |
| `fathomscan/FathomScan-tmp/v12_panels/pipe_render.py` | 667 | Final pipeline output (FathomScan 21dfb60 replay of the 25 Nov brain) in DEPTH blue, for Figs 1a and 4e. |
| `fathomscan/FathomScan-tmp/v12_panels/pipe_render_lobe.py` | 683 | Final pipeline output (FathomScan e35bd90 (lobe fix) replay of the 25 Nov brain) in DEPTH blue, for Figs 1a and 4e. |
| `fathomscan/FathomScan-tmp/v12_panels/pipe_render_runE.py` | 682 | Final pipeline output (FathomScan 21dfb60 replay of the 25 Nov brain) in DEPTH blue, for Figs 1a and 4e. |
| `fathomscan/FathomScan-tmp/v12_panels/runE_fig1c.py` | 4,720 | Fig. 1c (4 Dec 2026): the section of steps 4-5 (run E, slide 2, AP 6.0 mm), DeepSlice's single plane and DEPTH's placement, both at 10 um per pixel on white, on canvases of one size and scale, wide en ... |
| `fathomscan/FathomScan-tmp/v12_panels/runE_render_ds.py` | 4,274 | Fig. 1c DeepSlice side: v12_render_concept.py without the DEPTH-alone part, for run E. |
| `fathomscan/fig1a_step1_wholebrain.py` | 1,317 | Fig. 1a step 1 (9 Dec 2026, Ryoma): the four slides of the brain that step 6 rebuilds in 3D (scan of 19 Oct 2026, 16:24; 77 sections, olfactory bulb to cerebellum), in place of the 47-section series' slides. Same processing as fig |
| `fathomscan/fig_assets_v11_timeline.py` | 2,432 | Draft 11 (1 Dec 2026): Fig. 1b's and Fig. 6a's timeline from a released-code one-click run - the median-time of the three repeat runs of the 80-section brain (fast_3b, 30 Nov 2026, main 7b84819, 4/10/20 ms), replacing run E (16 Oc |
| `fathomscan/fig_assets_v9.py` | 5,830 | Image assets for the draft-9 schematics (Fig. 1a,b and Fig. 4a), from run E (16 Oct 2026, 78df9ec + DEPTH 0.3.0): the four stitched slides (merged, decimated), section 1's DEPTH reading (the canvas the network saw and its outputs) |
| `fathomscan/figures/v9/assets/timing_20261106/depthtime.py` | 2,332 | Per-section DEPTH-section and per-slide DEPTH-slide times on this PC, one at a time, full speed (all threads). python depthtime.py <out.json> <replay folder>... |
| `fathomscan/GT_gt1_export/gt_tool.html` | 48,514 |  |
| `fathomscan/GT_gt1_export/gt_tool_prepare.py` | 4,053 | Data for gt_tool.html (run once; writes gt_tool\): |
| `fathomscan/GT_gt1_export/piece_entries.py` | 4,261 | Per-piece series entries for sections whose pieces lie apart on the slide: each chosen piece as its own image, so it gets its own QuickNII placement and its own VisuAlign markers (VisuAlign warps a section's atlas smoothly and can |
| `fathomscan/GT_gt1_export/pieces_start.py` | 2,599 | QuickNII files for the per-piece entries (after piece_entries.py): each piece image as a 24-bit RGB PNG in rgb\, and rgb\gt1_pieces_start.xml / .json - each piece starting from its section's DeepSlice start (deepslice_all64.json)  |
| `fathomscan/GT_gt1_export/tilt_table.py` | 4,565 | Per-section cutting tilts from a finished QuickNII or VisuAlign series, for labelling face-down sections at the end, over the whole series (not section by section). |
| `fathomscan/make_acc_shots.py` | 5,313 | Fig. 6b,c from the 12 Nov 2026 brain (AAV-tdTomato aimed at Cg1/Cg2) as FathomScan registered it (replay folder C:/FathomScan-tmp/replay_nov12, current code): b, the atlas window on the section neares ... |
| `fathomscan/make_fig1_placed.py` | 3,215 | Fig. 1a step 5 and Fig. 4b (right): the damaged section of step 4 (AP 6.0 mm, hemispheres apart; the 47-section series) as placed, with the atlas outline fitted ("snapped") to the tissue, each hemisph ... |
| `fathomscan/make_fig1_reading.py` | 1,779 | Fig. 1a step 4 (4 Dec 2026): the reading of the section of steps 4-5 (run E, slide 2, AP 6.0 mm) by the latest DEPTH, taken from the replay's own atlas cache (replay_runElobe, FathomScan e35bd90). The same arrays as fig_assets_v9. |
| `fathomscan/make_oct29_panels.py` | 13,283 | Panels from the 29 Oct 2026 whole-brain scan (scan_20261029_124218, 4 slides, 64 sections), registered by FathomScan d0ba4c8 + DEPTH 0.5.0 as the app does after a scan (round14 replay with REPLAY_CAPT ... |
| `fathomscan/make_oct29_shots.py` | 3,727 | Fig. 6b,c from the 29 Oct 2026 whole-brain scan as FathomScan registered it (the round14 replay folder after a replay with d0ba4c8): b, the atlas window on the series, a face-down section shown (the o ... |
| `figures/analysis/e8_distances.py` | 3,498 | E8: DEPTH against experts on 27 sections of one brain (Fig. 4e, g). Each section was placed by hand by two of four experts (QuickNII plane, piece moves and split clips, no warp). For each section: the ... |
| `figures/analysis/e8_map.py` | 4,323 | E8: the atlas point FathomScan's placement gives a pixel of the slide (full-resolution rows, columns of the turned view), for a section as it lay on the slide - also a section made of pieces, whose pl ... |
| `figures/analysis/score_e8_gt1.py` | 6,976 | E8 helpers: the experts' and DEPTH's atlas points for a section image, tissue and ventricle masks, facing. DEPTH's placement: the replay of the E8 brain's scan (REPLAY). Each section image's crop on i ... |
| `figures/analysis/fig_e8_benchmark_draft.py` | 8,026 | E8: DEPTH vs experts, plane-only atlas distance (Fig. 4e, g). a intact sections, b damaged sections: expert vs expert beside DEPTH vs experts, paired by  ... |
| `figures/analysis/fig_stats.py` | 11,771 | P values for the head-to-head comparisons in draft 9's figures (4 Nov 2026; user: "add stats symbols or p-values to figures wherever appropriate to show better performance with FathomScan and DEPTH"). |
| `figures/ed_v10_depth.py` | 22,172 | Draft 10 restyle (13 Nov 2026) of two Extended Data figures, for Nature Methods ("tiny verbose texts"): old Extended Data Fig. 11 (new 6; how DEPTH places a section, and a series) and old Extended Dat ... |
| `figures/ed_v10_laser.py` | 15,353 | Draft 10 restyle (13 Nov 2026) of the two reflection-autofocus figures, drawn for Nature Methods. |
| `figures/ed_v10_pieces.py` | 22,223 | Draft 10 (13 Nov 2026): Extended Data Figs. 10, 12, 13 and 14 (draft-9 numbers) redrawn in Nature Methods style: 5-7 pt text, no sentences inside the figure, one grid. Same data, numbers and panels as figs_v9_ed.ed10/ed12/ed13/ed1 |
| `figures/ed_v10_routes.py` | 32,964 | Draft 10 (13 Nov 2026) restyle of three older Extended Data figures, for Nature Methods: no notes inside the figure, 5-7 pt text, a common grid. The data and what each panel shows are unchanged. pytho ... |
| `figures/ed_v10_score.py` | 5,239 | Draft 10 restyle (13 Nov 2026) of "How the focus score decides where a sweep lands" (draft-9 Extended Data Fig. 5, panels a-d), drawn for Nature Methods. Data and drawing as fig_focus_score.fig_focus_score (left untouched): figure |
| `figures/ed_v10_seams.py` | 17,271 | Draft 10 restyle (13 Nov 2026) of three Extended Data / Supplementary figures, Nature Methods style: 5-7 pt labels only, no notes inside the figure (they are the legend's). Old (draft-9) numbers, as i ... |
| `figures/ed_v11_schem.py` | 5,806 | Draft 11 (1 Dec 2026): schematics of DEPTH's training-data generators, replacing draft 10's Supplementary Tables 14-16 (every parameter is in the generator code and its configuration). Two panels, each appended below its Extended  |
| `figures/fig1_v10.py` | 17,675 | Figure 1 of draft 10 (13 Nov 2026), redrawn in the journal's style: the same panels a-f and the same data as figs_v9.fig1 drew from schem_v9.pipeline / timeline, make_figures.fig1 (time per field, the whole slide) and figs_v7.fig1 |
| `figures/fig2_v10.py` | 22,949 | Fig. 2 of draft 10 (13 Nov 2026): the figure the legend describes, drawn for the first time as one figure (drafts 7-9 showed draft 7's Fig. 2 under it). a, the slide and its in-focus height; b, r.m.s. ... |
| `figures/fig3_v9.py` | 13,043 | Fig. 3 of draft 9 (19 Oct 2026; user: "all can fit fig3 if we adjust panel sizes and cut some data categories"): seam placement (a-c), illumination at the seams (d-f, was Extended Data Fig. 6) and the comparison with other acquisi |
| `figures/fig4_v10.py` | 19,003 | Figure 4, draft 10 restyle (13 Nov 2026; "tiny verbose texts ... unusual for Nature Methods"): the same panels and data as the draft-9 fig4 (DEPTH-slide, DEPTH-section, training data, distance to each expert, error by region and s |
| `figures/fig5j_vs120.py` | 7,704 | Fig. 5j (8 Dec 2026): the Olympus VS120 on the same four slides at 10x, drawn in the style of Fig. 5h,i (figlib only; no make_figures, so it also renders on the training PC). Data: analysis/vs120/results/fig5j_data.json (analysis/ |
| `figures/fig_benchmark.py` | 7,425 | Figure 5 of the Article: the same 114 fields with the tools supplied for the microscope. |
| `figures/fig_ed_extra.py` | 6,498 | Extended Data figures: stitched outputs compared, and seams at 5% vs 10% overlap. |
| `figures/fig_focus_score.py` | 5,582 | Extended Data Fig. 5: how the focus score decides where a sweep lands. |
| `figures/fig_h2h.py` | 18,857 | The three tools on one whole slide, 3 October 2026: time, focus, seams and flatness. |
| `figures/fig_laser.py` | 8,984 | Figure 2 of the Article: why a reflection autofocus does not follow tissue. |
| `figures/fig_laser_ed.py` | 7,150 | Extended Data figure: where the reflection-referenced laser autofocus fails, and why. |
| `figures/fig_vs120_focus.py` | 7,819 | Focus error of FathomScan and the Olympus VS120 on the same four slides at 10x, in the style of Extended Data Fig. 10d (8 Dec 2026). Both against their own z-stacks with the same truth (analysis/tenx_vs120_stacks.py; analysis/vs12 |
| `figures/figlib.py` | 14,375 | Minimal figure drawing on QPainter, in millimetres. |
| `figures/figs_v10_fig5.py` | 12,165 | Draft 10 (13 Nov 2026): Figure 5 redrawn in Nature Methods style - 5-7 pt text, no sentences inside the figure, one grid. Same data and statistics as draft 9's panels (figs_v9_ed.fig5a, figs_v9_boxes.fig5b/c, figs_v9_slide.fig5d_b |
| `figures/figs_v12.py` | 48,576 | The manuscript's figures (draft 12, 4 Dec 2026): the 25 Nov brain for the new examples, the Extended Data grouping, no new Micro-Manager baseline. Main figures: DEPTH four (1-4), FathomScan one (5), t ... |
| `figures/figs_v12_sources.py` | 3,224 | Draft 12 vector sources (4 Dec 2026): the drawing function behind every draft 10/11 image that figs_v12.py cuts panels from, so the panels can be drawn as vectors (shifted and clipped) instead of cut from 600-dpi PNGs. python figs |
| `figures/figs_v7.py` | 59,162 | Figures for draft 6 of the FathomScan manuscript: draft 5's (figs_v5.py, lineup of 4 October 2026, PLAN_v5.md) with the 10x data of 6 October 2026 in place of their placeholders - Fig. 1d (10x scans on the time-area axes), 1e (the |
| `figures/figs_v8.py` | 5,772 | Draft 8 figures that are re-arrangements of draft-7 panels (9 Oct 2026; user: "Do them. You can include placeholders for missing figures"): Fig. 4 (seams), Fig. 5 (commercial scanner - placeholders - supplied routes, nuclei agains |
| `figures/figs_v9.py` | 10,811 | Draft 9 figures for DEPTH (19 Oct 2026; user: "update manuscript with placeholders ... 2-3 main figures for DEPTH"): Fig. 4 (the network and its accuracy), Fig. 5 (damage, series, outline fit) and Fig. 6 (one click to the 3D brain |
| `figures/figs_v9_acc.py` | 10,967 | Fig. 6b,c,e from the brain scanned 12 Nov 2026 (AAV-tdTomato aimed at Cg1/Cg2, PV interneurons; user, 12 Nov): registered by FathomScan (replay folder C:/FathomScan-tmp/replay_nov12, 91c1d26 and later). b, c: screenshots (make_acc |
| `figures/figs_v9_boxes.py` | 10,602 | Draft 9, 4 Nov 2026 (user: "those bar graphs. Perhaps box plots with data points overlaid look better?"): Figs. 4c, 4d, 5b and 5c as box plots over every section or image, on log axes (errors run from tens of µm to millimetres), w |
| `figures/figs_v9_depthdata.py` | 13,097 | Draft 9, 28 Oct 2026: panels drawn from the DEPTH training PC's paper data (Z:\People\Ryoma\DEPTH-paper-data, copied to figures/v9/assets/depth_paper_data): Fig. 4b (training data), Fig. 4d (error by region and series, DEPTH 0.3.0 |
| `figures/figs_v9_ed.py` | 18,665 | Draft 9, 5 Nov 2026: panels drawn from the DEPTH training PC's delivered paper data (DEPTH-paper-data items 03-06 and 08, copied to figures/v9/assets/depth_paper_data/03..08): Fig. 5a (the damage benchmark's seven types on one tes |
| `figures/figs_v9_oct29.py` | 7,013 | Draft 9 panels from the 29 Oct 2026 whole-brain scan (4 slides, 64 sections; FathomScan d0ba4c8, DEPTH 0.5.0), made by make_oct29_panels.py and make_oct29_shots.py into figures/v9/assets/oct29 (5-6 Nov 2026). A stand-in until othe |
| `figures/figs_v9_slide.py` | 27,125 | Draft 9, 5 Nov 2026: the slide model (DEPTH 0.5.0, slide_v8), from the training PC's item 11 (figures/v9/assets/depth_paper_data/11_slide_model): Fig. 5d (one real slide and its sections from the slid ... |
| `figures/figs_v9_time.py` | 4,809 | Fig. 6d (6 Nov 2026; user: "more time panels like CPU time per section with errors info"): time on the mini PC (AMD Ryzen 5 5500U, 6 cores / 12 threads), every value drawn with its spread - DEPTH-slide per slide and DEPTH-section  |
| `figures/GT_gt1_export/gt_results_check.py` | 7,985 | Check a gt_tool.html results file: rebuild every section's atlas labels in Python from what was saved (QuickNII anchoring, pieces' moves and clips, splits, warp points) and compare them with the labels the page saved. |
| `figures/GT_gt1_export/gt_results_read.py` | 2,064 | Read a results file saved by gt_tool.html (gt_results_<initials>_<series>.json). |
| `figures/make_figures.py` | 49,983 | Figures for the FathomScan manuscript. python make_figures.py # every figure python make_figures.py 1 2 S3 # just these Every number drawn here is read from analysis/*.json (computed from the scan rec ... |
| `figures/schem_v9.py` | 10,813 | Draft-9 schematics (19 Oct 2026, user: "improve pipeline schematics and network architecture schematics for DEPTH"): pipeline(f, y) - Fig. 1a, one click from slides to the 3D brain, each step shown by its real output from run E; t |
| `figures/schem_v9_depth.py` | 7,439 | Fig. 4a (draft 9): DEPTH's network, with run E section 24's real canvas and outputs (slide 2, AP 6.0 mm, hemispheres lying apart; DEPTH's reading kept during the scan) and its pieces as DEPTH fits them. Assets: fig_assets_v9.py. |
| `figures/stats_marks.py` | 3,975 | P values and significance marks for draft 9's figures, read from analysis/fig_stats.json (analysis/fig_stats.py): two-sided Wilcoxon signed-rank, paired by unit, Holm within each panel (4 Nov 2026). |

## Every staged output

| Staged output | Bytes |
|---|---|
| `outputs/analysis/ab_focus_errors.json` | 54,743 |
| `outputs/analysis/ab_focus_summary.json` | 34,055 |
| `outputs/analysis/basic_flat.json` | 234,297 |
| `outputs/analysis/benchmark_errors.json` | 284,050 |
| `outputs/analysis/benchmark_summary.json` | 63,690 |
| `outputs/analysis/brain_series.json` | 3,620 |
| `outputs/analysis/cal1_focus_summary.json` | 7,387 |
| `outputs/analysis/cells_defocus.json` | 122,227 |
| `outputs/analysis/cells_defocus_cp_default.json` | 189,092 |
| `outputs/analysis/cells_defocus_cp_tuned.json` | 198,093 |
| `outputs/analysis/cells_defocus_spots.json` | 201,612 |
| `outputs/analysis/cells_defocus_spots_k2.json` | 128,654 |
| `outputs/analysis/cells_defocus_spots_k4.json` | 128,559 |
| `outputs/analysis/cells_defocus_spots_k8.json` | 128,430 |
| `outputs/analysis/cidre_flat.json` | 103,525 |
| `outputs/analysis/clamp_check_4x_h2h.json` | 144,073 |
| `outputs/analysis/current_runs_summary.json` | 8,533 |
| `outputs/analysis/data/focus_exp_a.json` | 28,456 |
| `outputs/analysis/data/focus_exp_b.json` | 23,860 |
| `outputs/analysis/data/focus_exp_c.json` | 23,866 |
| `outputs/analysis/data/focus_exp_d.json` | 11,928 |
| `outputs/analysis/data/focus_exp_e.json` | 11,912 |
| `outputs/analysis/data/focus_exp_f.json` | 23,870 |
| `outputs/analysis/data/focus_exp_g.json` | 35,866 |
| `outputs/analysis/data/focus_fields.json` | 663 |
| `outputs/analysis/depth_tables/augmentations.csv` | 5,584 |
| `outputs/analysis/depth_tables/synth_section_params.csv` | 7,876 |
| `outputs/analysis/depth_tables/synth_slide_params.csv` | 7,867 |
| `outputs/analysis/example_focus.json` | 33,742 |
| `outputs/analysis/example_focus_example_head.json` | 33,496 |
| `outputs/analysis/fig_stats.json` | 16,119 |
| `outputs/analysis/fig_stats_table.md` | 6,673 |
| `outputs/analysis/final_summary.json` | 12,180 |
| `outputs/analysis/flat_residual_flatA_1_flatB_1.json` | 74,318 |
| `outputs/analysis/flat_residual_flatA_2_flatB_2.json` | 74,314 |
| `outputs/analysis/flats.json` | 465 |
| `outputs/analysis/focus_ablation.json` | 28,681 |
| `outputs/analysis/focus_accuracy.json` | 25,181 |
| `outputs/analysis/focus_blocks.json` | 4,503 |
| `outputs/analysis/focus_effort.json` | 5,466 |
| `outputs/analysis/focus_score_eval.json` | 540,019 |
| `outputs/analysis/focus_score_eval_dev.json` | 541,018 |
| `outputs/analysis/focus_score_eval_release.json` | 540,019 |
| `outputs/analysis/focus_strategies.json` | 10,906 |
| `outputs/analysis/focus_surface.json` | 62,479 |
| `outputs/analysis/focus_surface_blocks.json` | 962,672 |
| `outputs/analysis/focus_variogram_slides.json` | 594,694 |
| `outputs/analysis/fourx_light_ab.json` | 1,404 |
| `outputs/analysis/fourx_replicates_final.json` | 2,398 |
| `outputs/analysis/fourx_s5_clamp.json` | 1,166 |
| `outputs/analysis/fourx_s9_clamp.json` | 1,166 |
| `outputs/analysis/fourx_timing_final.json` | 2,929 |
| `outputs/analysis/fourx_wholeslide_final.json` | 2,162 |
| `outputs/analysis/headtohead_flat.json` | 67,295 |
| `outputs/analysis/headtohead_flat_self.json` | 31,813 |
| `outputs/analysis/headtohead_radial.json` | 11,748 |
| `outputs/analysis/headtohead_seamprofile.json` | 173,890 |
| `outputs/analysis/headtohead_seams.json` | 15,931 |
| `outputs/analysis/headtohead_summary.json` | 135,163 |
| `outputs/analysis/laser_survey.json` | 27,566 |
| `outputs/analysis/laser_vs_neighbours.json` | 11,562 |
| `outputs/analysis/lock_history.json` | 2,768 |
| `outputs/analysis/overlap_seams.json` | 94,259 |
| `outputs/analysis/per_section.json` | 20,501 |
| `outputs/analysis/r2_summary.json` | 11,950 |
| `outputs/analysis/replicate_summary.json` | 17,661 |
| `outputs/analysis/scaling_summary.json` | 4,589 |
| `outputs/analysis/seam_geometry.json` | 50,749 |
| `outputs/analysis/seam_geometry_fit.json` | 7,471 |
| `outputs/analysis/seam_methods_same_scan.json` | 82,009 |
| `outputs/analysis/seam_paired.json` | 1,441 |
| `outputs/analysis/seam_placed_reg_1.json` | 73,670 |
| `outputs/analysis/seam_truth_cal1.json` | 69,763 |
| `outputs/analysis/seam_truth_reg_1.json` | 111,097 |
| `outputs/analysis/seam_truth_rep3.json` | 83,551 |
| `outputs/analysis/seam_truth_rep3_fiji_fused.json` | 35,767 |
| `outputs/analysis/sections.json` | 2,388 |
| `outputs/analysis/speed_ab_summary.json` | 13,404 |
| `outputs/analysis/speed_series_summary.json` | 7,024 |
| `outputs/analysis/stats_e3.json` | 4,214 |
| `outputs/analysis/stats_existing.json` | 3,526 |
| `outputs/analysis/supp_table6_current.md` | 1,757 |
| `outputs/analysis/supp_table6_speed.md` | 2,770 |
| `outputs/analysis/supp_table7.md` | 3,407 |
| `outputs/analysis/supp_table_final_summary.md` | 2,095 |
| `outputs/analysis/supp_table_r2_summary.md` | 2,066 |
| `outputs/analysis/supp_table_speed.md` | 2,358 |
| `outputs/analysis/supp_table_speed_ab_summary.md` | 2,357 |
| `outputs/analysis/supp_tables.md` | 4,872 |
| `outputs/analysis/tenx_replay.json` | 3,341 |
| `outputs/analysis/tenx_replay_step4.json` | 3,353 |
| `outputs/analysis/tenx_replicates.json` | 2,540 |
| `outputs/analysis/tenx_replicates_final.json` | 2,679 |
| `outputs/analysis/tenx_s11_partial.json` | 1,931 |
| `outputs/analysis/tenx_s5_clamp_partial.json` | 1,179 |
| `outputs/analysis/tenx_s5_rep1.json` | 1,519 |
| `outputs/analysis/tenx_s9_clamp_partial.json` | 1,211 |
| `outputs/analysis/tenx_s9_rep1.json` | 1,683 |
| `outputs/analysis/tenx_step_ab.json` | 1,312 |
| `outputs/analysis/tenx_surface.json` | 5,307 |
| `outputs/analysis/tenx_timing.json` | 1,223 |
| `outputs/analysis/tenx_timing_final.json` | 2,316 |
| `outputs/analysis/tenx_vs120_stacks.json` | 306,904 |
| `outputs/analysis/tenx_wholeslide_20261201.json` | 680 |
| `outputs/analysis/tier_errors.json` | 31,699 |
| `outputs/analysis/timing_relfit_fig1d.json` | 595 |
| `outputs/analysis/twentyx_clamp_ab.json` | 2,107 |
| `outputs/analysis/twentyx_ffexp_ab.json` | 2,047 |
| `outputs/analysis/twentyx_ffexp_s9.json` | 1,276 |
| `outputs/analysis/twentyx_noclamp.json` | 2,102 |
| `outputs/analysis/twentyx_replay.json` | 4,518 |
| `outputs/analysis/twentyx_replay_clamp.json` | 6,071 |
| `outputs/analysis/twentyx_replicates.json` | 2,853 |
| `outputs/analysis/twentyx_replicates_campaign.json` | 2,833 |
| `outputs/analysis/twentyx_replicates_final.json` | 2,496 |
| `outputs/analysis/twentyx_replicates_s11.json` | 2,033 |
| `outputs/analysis/twentyx_same_place.json` | 319 |
| `outputs/analysis/twentyx_seam_placed.json` | 18,756 |
| `outputs/analysis/twentyx_surface.json` | 7,073 |
| `outputs/analysis/twentyx_timing.json` | 2,271 |
| `outputs/analysis/twentyx_timing_campaign.json` | 2,381 |
| `outputs/analysis/vs120/results/fig5j_data.json` | 88,465 |
| `outputs/analysis/vs120/results/focus_likeforlike.json` | 7,451 |
| `outputs/analysis/vs120/results/fs_seams_B1.json` | 940,935 |
| `outputs/analysis/vs120/results/fs_seams_B2.json` | 968,151 |
| `outputs/analysis/vs120/results/fs_seams_B3.json` | 1,040,353 |
| `outputs/analysis/vs120/results/fs_seams_B4.json` | 696,012 |
| `outputs/analysis/vs120/results/fs_seams_summary.json` | 18,370 |
| `outputs/analysis/vs120/results/grid_S2.json` | 25,833 |
| `outputs/analysis/vs120/results/grid_S3.json` | 26,097 |
| `outputs/analysis/vs120/results/grid_S4.json` | 25,763 |
| `outputs/analysis/vs120/results/grid_S5.json` | 25,631 |
| `outputs/analysis/vs120/results/locate.json` | 14,490 |
| `outputs/analysis/vs120/results/vs120_seams_S2.json` | 1,570,636 |
| `outputs/analysis/vs120/results/vs120_seams_S3.json` | 1,519,571 |
| `outputs/analysis/vs120/results/vs120_seams_S4.json` | 1,631,316 |
| `outputs/analysis/vs120/results/vs120_seams_S5.json` | 1,197,474 |
| `outputs/analysis/vs120/results/vs120_sharp.json` | 2,116,401 |
| `outputs/analysis/vs120/results/vs120_truth.json` | 554,790 |
| `outputs/benchmark/focus_benchmark.json` | 57,463 |
| `outputs/benchmark/hl04/basin_center_r09c02.csv` | 1,202 |
| `outputs/benchmark/hl04/laser_drift_warmup.csv` | 4,951 |
| `outputs/benchmark/hl04/laser_warmup.json` | 18,850 |
| `outputs/benchmark/hl04/lock_survey_all.json` | 26,141 |
| `outputs/benchmark/hl04/map_center_after_ref.csv` | 3,354 |
| `outputs/benchmark/hl04/map_center_afternoon.csv` | 2,908 |
| `outputs/benchmark/hl04/map_center_high.csv` | 3,877 |
| `outputs/benchmark/hl04/map_center_r09c02.csv` | 10,518 |
| `outputs/benchmark/hl04/map_r18c05.csv` | 5,000 |
| `outputs/benchmark/hl04/map_r18c05_high.csv` | 3,139 |
| `outputs/benchmark/hl04/offset_check.json` | 1,711 |
| `outputs/benchmark/hl04/offset_check2.json` | 1,115 |
| `outputs/benchmark/hl04/pair_check_after_off.json` | 514 |
| `outputs/benchmark/hl04/pair_check_after_on.json` | 524 |
| `outputs/benchmark/hl04/pair_check_before.json` | 1,266 |
| `outputs/benchmark/hl04/retry_r08c03.csv` | 579 |
| `outputs/benchmark/hl04/retry_r18c02.csv` | 723 |
| `outputs/benchmark/hl04/surface_reference.json` | 820 |
| `outputs/benchmark/hl04/surface_reference_laseroff.json` | 901 |
| `outputs/benchmark/hl04/surface_reference_pair_off.json` | 900 |
| `outputs/benchmark/hl04/surface_reference_pair_on.json` | 888 |
| `outputs/benchmark/hl04/surface_reference_pm_warm.json` | 901 |
| `outputs/benchmark/hl04_params_before_4x.json` | 490 |
| `outputs/benchmark/inspect_385.json` | 11,059 |
| `outputs/benchmark/positions_default.json` | 11,360 |
| `outputs/benchmark/positions_inspect.json` | 306 |
| `outputs/benchmark/replicate/look_385.json` | 30,114 |
| `outputs/benchmark/replicate/positions_ab.json` | 24,743 |
| `outputs/benchmark/replicate/positions_ab_drift.json` | 2,830 |
| `outputs/benchmark/replicate/positions_e3.json` | 35,584 |
| `outputs/benchmark/replicate/positions_e3_drift.json` | 3,922 |
| `outputs/benchmark/replicate/positions_look.json` | 1,127 |
| `outputs/benchmark/replicate/positions_rep.json` | 19,305 |
| `outputs/benchmark/replicate/positions_rep_drift.json` | 2,155 |
| `outputs/benchmark/replicate/truth_ab_385.json` | 696,930 |
| `outputs/benchmark/replicate/truth_ab_drift_385.json` | 77,419 |
| `outputs/benchmark/replicate/truth_e3_385.json` | 695,581 |
| `outputs/benchmark/replicate/truth_e3_drift_385.json` | 77,192 |
| `outputs/benchmark/replicate/truth_rep_385.json` | 697,045 |
| `outputs/benchmark/replicate/truth_rep_drift_385.json` | 77,460 |
| `outputs/benchmark/truth_385.json` | 583,914 |
| `outputs/experiments/damage_survey/damage_survey.json` | 140,206 |
| `outputs/experiments/E8_gt1/crops.json` | 10,043 |
| `outputs/experiments/E8_gt1/e8_distances.json` | 5,165 |
| `outputs/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03/fathomscan_runs/reg_1/scans/scan_20261003_222216/area1/ashlar_positions.json` | 11,067 |
| `outputs/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03/fathomscan_runs/reg_1/scans/scan_20261003_222216/area1/bigstitcher/bigstitcher_timing.json` | 79 |
| `outputs/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03/fathomscan_runs/reg_1/scans/scan_20261003_222216/area1/mist/mist_timing.json` | 561 |
| `outputs/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03/fathomscan_runs/reg_1/scans/scan_20261003_222216/area1/registered_offsets.json` | 12,407 |
| `outputs/FathomScan-data/from_C_ZaberScope/speed_2026-10-02/fathomscan_runs/fin_new_02/scans/scan_20261003_003616/area1/records.jsonl` | 319,971 |
| `outputs/FathomScan-data/from_C_ZaberScope/speed_2026-10-02/fathomscan_runs/fin_new_02/scans/scan_20261003_003616/area1/TileConfiguration_ch385.txt` | 7,727 |
| `outputs/FathomScan-data/from_Z_FathomScan-data/obj10x_2026-10-06/fathomscan_runs/s8_rep1/scans/scan_20261006_205933/area1/records.jsonl` | 104,522 |
| `outputs/FathomScan-data/from_Z_FathomScan-data/obj10x_2026-10-06/fathomscan_runs/s8_rep1/scans/scan_20261006_205933/area1/TileConfiguration_ch385.txt` | 2,550 |
| `outputs/FathomScan-data/obj20x_campaign2/fathomscan_runs/s8_patch20x/scans/scan_20261008_004106/area1/records.jsonl` | 30,076 |
| `outputs/FathomScan-data/obj20x_campaign2/fathomscan_runs/s8_patch20x/scans/scan_20261008_004106/area1/TileConfiguration_ch385.txt` | 804 |
| `outputs/FathomScan-data/tmp_from_C_20261021/round2_runs/speed_E/scans/scan_20261016_203545/slot2/records.jsonl` | 248,117 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/registered_offsets.json` | 13,035 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot1/acquisition.json` | 441,181 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot1/atlas_registration.json` | 2,813,802 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot1/atlas_series.json` | 519 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot1/TileConfiguration_ch385.txt` | 8,094 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot2/acquisition.json` | 404,812 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot2/atlas_registration.json` | 1,721,122 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot2/TileConfiguration_ch385.txt` | 7,391 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot3/acquisition.json` | 367,959 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot3/atlas_registration.json` | 1,917,581 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot3/TileConfiguration_ch385.txt` | 6,751 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot4/acquisition.json` | 369,857 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot4/atlas_registration.json` | 2,830,063 |
| `outputs/FathomScan-tmp/replay_gt1_5596722/slot4/TileConfiguration_ch385.txt` | 6,751 |
| `outputs/FathomScan-tmp/round26_5596722/extent3d.json` | 8,343 |
| `outputs/FathomScan-tmp/round26_5596722/fig6e.json` | 94,801 |
| `outputs/FathomScan-tmp/round26_5596722/fig6e_images.json` | 652 |
| `outputs/FathomScan-tmp/round26_5596722/measure/regions.csv` | 1,773,554 |
| `outputs/FathomScan-tmp/round26_5596722/signal.json` | 139,355 |
| `outputs/FathomScan-tmp/v12_panels/render/ap_pipeline.json` | 74 |
| `outputs/figures/assets/cells_examples.json` | 557 |
| `outputs/figures/assets/fig4_crops.json` | 1,100 |
| `outputs/figures/assets/fig4_profiles.json` | 106,916 |
| `outputs/figures/v12/FIG6_NUMBERS.md` | 1,675 |
| `outputs/figures/v12/src/fig1c2/brain.json` | 115 |
| `outputs/figures/v12/src/fig1c2/fig1c2.json` | 233 |
| `outputs/figures/v12/src/item21/binned.csv` | 13,330 |
| `outputs/figures/v12/src/item21/per_section_b.csv` | 37,918 |
| `outputs/figures/v12/src/item21/README.md` | 5,867 |
| `outputs/figures/v12/src/item21/summary.json` | 2,398 |
| `outputs/figures/v12/src/item22/damage_per_image_ablations.csv` | 226,316 |
| `outputs/figures/v12/src/item22/damage_summary_by_type_ablations.csv` | 2,445 |
| `outputs/figures/v12/src/item22/gt_summary_ablations.csv` | 990 |
| `outputs/figures/v12/src/item22/paired_comparisons.csv` | 1,610 |
| `outputs/figures/v12/src/item22/per_section_errors_ablations.csv` | 25,775 |
| `outputs/figures/v12/src/item22/README.md` | 7,220 |
| `outputs/figures/v12/src/item22/validation_curves.csv` | 2,134 |
| `outputs/figures/v9/assets/acc_20261112/extent3d.json` | 8,343 |
| `outputs/figures/v9/assets/acc_20261112/fig6e.json` | 94,801 |
| `outputs/figures/v9/assets/acc_20261112/fig6e_images.json` | 652 |
| `outputs/figures/v9/assets/acc_20261112/shots.json` | 363 |
| `outputs/figures/v9/assets/depth_paper_data/03/type3_labels.npz` | 1,508,758 |
| `outputs/figures/v9/assets/depth_paper_data/04/render_only/tiles.csv` | 538 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile01_coords.npz` | 148,037 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile02_coords.npz` | 414,714 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile03_coords.npz` | 523,215 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile04_coords.npz` | 390,408 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile05_coords.npz` | 1,279,687 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile06_coords.npz` | 961,880 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile07_coords.npz` | 529,963 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile08_coords.npz` | 482,490 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile09_coords.npz` | 39,309 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile10_coords.npz` | 231,041 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile11_coords.npz` | 548,187 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile12_coords.npz` | 908,624 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile13_coords.npz` | 1,111,073 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile14_coords.npz` | 1,186,077 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile15_coords.npz` | 1,499,296 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile16_coords.npz` | 864,632 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile17_coords.npz` | 630,579 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile18_coords.npz` | 1,008,151 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile19_coords.npz` | 1,088,880 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile20_coords.npz` | 146,020 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile21_coords.npz` | 647,616 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile22_coords.npz` | 287,591 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile23_coords.npz` | 357,663 |
| `outputs/figures/v9/assets/depth_paper_data/04/tile24_coords.npz` | 774,471 |
| `outputs/figures/v9/assets/depth_paper_data/04/tiles.csv` | 4,351 |
| `outputs/figures/v9/assets/depth_paper_data/08/validation_curve.csv` | 1,571 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item03/damage_per_image.csv` | 166,017 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item06/piece_outputs.csv` | 119,311 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item10/pairwise_distances.csv` | 1,633,912 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good01_typical_Calb1_0041_71661825_outlines.npz` | 105,574 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good02_typical_CamKII_CamKII_317_8_tTA_lacZ_Xgal_s327_outlines.npz` | 70,682 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good03_typical_GLT1a_641_2002_2568_NM01_s034_10x_A_outlines.npz` | 35,040 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good04_typical_Myelin_641_2002_2565_NM01_s007_10x_M_outlines.npz` | 24,150 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good05_typical_PcP2_1261_PcP2_tTA_lacZ_Xgal_NR_s134_outlines.npz` | 61,919 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good06_typical_Pitx3_6517_Pitx3_tTA_lacZ_Xgal_s071_outlines.npz` | 73,916 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good07_typical_bAmyloid_761_3165_4806_tg2576_m287_4G8_s135_outlines.npz` | 70,328 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good08_best_p02_bAmyloid_761_3165_4806_tg2576_m287_4G8_s059_outlines.npz` | 57,083 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good09_best_p05_Calb1_0181_71662471_outlines.npz` | 195,430 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good10_best_p08_GLT1a_641_2002_2568_NM01_s109_10x_A_outlines.npz` | 64,621 |
| `outputs/figures/v9/assets/depth_paper_data/13_depth_0_5_0/item12/good_examples.csv` | 1,555 |
| `outputs/figures/v9/assets/depth_paper_data/15_pipeline_overlays/good_examples_pipeline.csv` | 1,027 |
| `outputs/figures/v9/assets/depth_paper_data/24_grouping_e35bd90/grouping_per_section.csv` | 112,422 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good01_typical_Calb1_0041_71661825_deepslice_outlines.npz` | 91,553 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good01_typical_Calb1_0041_71661825_pipeline_outlines.npz` | 98,969 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good02_typical_CamKII_CamKII_317_8_tTA_lacZ_Xgal_s327_deepslice_outlines.npz` | 63,993 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good02_typical_CamKII_CamKII_317_8_tTA_lacZ_Xgal_s327_pipeline_outlines.npz` | 69,646 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good03_typical_GLT1a_641_2002_2568_NM01_s034_10x_A_deepslice_outlines.npz` | 30,603 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good03_typical_GLT1a_641_2002_2568_NM01_s034_10x_A_pipeline_outlines.npz` | 32,069 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good04_typical_Myelin_641_2002_2565_NM01_s007_10x_M_deepslice_outlines.npz` | 19,253 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good04_typical_Myelin_641_2002_2565_NM01_s007_10x_M_pipeline_outlines.npz` | 21,068 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good05_typical_PcP2_1261_PcP2_tTA_lacZ_Xgal_NR_s134_deepslice_outlines.npz` | 54,110 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good05_typical_PcP2_1261_PcP2_tTA_lacZ_Xgal_NR_s134_pipeline_outlines.npz` | 56,958 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good06_typical_Pitx3_6517_Pitx3_tTA_lacZ_Xgal_s071_deepslice_outlines.npz` | 68,081 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good06_typical_Pitx3_6517_Pitx3_tTA_lacZ_Xgal_s071_pipeline_outlines.npz` | 68,343 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good07_typical_bAmyloid_761_3165_4806_tg2576_m287_4G8_s135_deepslice_outlines.npz` | 64,696 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good07_typical_bAmyloid_761_3165_4806_tg2576_m287_4G8_s135_pipeline_outlines.npz` | 67,377 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good08_best_p02_bAmyloid_761_3165_4806_tg2576_m287_4G8_s059_deepslice_outlines.npz` | 51,157 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good08_best_p02_bAmyloid_761_3165_4806_tg2576_m287_4G8_s059_pipeline_outlines.npz` | 52,441 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good09_best_p05_Calb1_0181_71662471_deepslice_outlines.npz` | 169,695 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good09_best_p05_Calb1_0181_71662471_pipeline_outlines.npz` | 189,368 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good10_best_p08_GLT1a_641_2002_2568_NM01_s109_10x_A_deepslice_outlines.npz` | 59,260 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/good10_best_p08_GLT1a_641_2002_2568_NM01_s109_10x_A_pipeline_outlines.npz` | 60,303 |
| `outputs/figures/v9/assets/depth_paper_data/27_testset_on_main/testset_per_section.csv` | 68,518 |
| `outputs/figures/v9/assets/depth_paper_data/per_section_errors_v050.csv` | 174,456 |
| `outputs/figures/v9/assets/depth_paper_data/series.json` | 37,844 |
| `outputs/figures/v9/assets/oct29/numbers.json` | 5,857 |
| `outputs/figures/v9/assets/oct29/series.json` | 7,089 |
| `outputs/figures/v9/assets/oct29/shots.json` | 338 |
| `outputs/figures/v9/assets/s1_piece_cells.npy` | 65,664 |
| `outputs/figures/v9/assets/s1_placed_snapped.json` | 306 |
| `outputs/figures/v9/assets/s1_pred.npz` | 1,459,658 |
| `outputs/figures/v9/assets/timeline_fast3b.json` | 460 |
| `outputs/figures/v9/assets/timeline_runE.json` | 405 |
| `outputs/figures/v9/assets/timing_20261106/timing_depth.json` | 32,730 |
| `outputs/figures/v9/assets/timing_20261106/timing_steps.json` | 109,199 |
| `outputs/GT_gt1_export/gt_tool/pieces.json` | 14,557 |
