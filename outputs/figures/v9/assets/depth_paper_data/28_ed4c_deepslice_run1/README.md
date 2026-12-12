# 28: ED Fig. 4c DeepSlice outlines from DeepSlice run 1

Made on the DEPTH training PC on 11 Dec 2026: DeepSlice shown throughout as in its published runs and the Methods.

- **Source.** `E:\section_registration_model\paper\out\gt050\deepslice_ensemble_ai.json`, DeepSlice 1.2.8 `predict(ensemble=True)` + `propagate_angles()`. This is the run behind `err_ds_ensemble_ai`.
- **How drawn.** By `ed4c_run1_outlines.py` (in this folder), using the same function and format as item 27 (`worst_sections.outline`, 25-µm annotation). Each file has `deepslice_boundary`, `deepslice_brain` and `experts_boundary` (bool, image pixels), plus a quick-look `*_deepslice_overlay.png`.
- **Check.** Each example's error was recomputed from the anchoring drawn here, and it equals `err_ds_ensemble_ai` for all ten (`good_examples_deepslice_run1.csv`).
- **Against item 27:**
  - eight of the ten are pixel-identical;
  - CamKII s327 differs (253.3 → 257.0 µm);
  - bAmyloid s059 differs by 588 boundary pixels (515.7 → 515.5 µm);
  - the experts' outlines are identical in all ten.
- **For ED 4c**, use these ten files in place of item 27's `*_deepslice_outlines.npz`. The file names are the same.
