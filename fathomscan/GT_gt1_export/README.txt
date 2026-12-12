Expert placements for the E8 comparison (Fig. 4e, g)
====================================================

The rules below were fixed before any placement was scored.

Sections
  - Sections of one brain imaged with FathomScan (DAPI, 10 um/px), from the olfactory bulbs to the posterior brain.
  - Bulb-only sections (no cortex or striatum in the image) were not placed by hand.
  - A section out of focus was replaced by the next section in the series.
  - Each scored section was placed by two of four experts, blind to DEPTH. The experts were not told which of their
    sections another expert also placed.

Placing
  1. QuickNII (mouse build, Allen CCFv3 2017, 25 um). Each section starts from DeepSlice's prediction (DeepSlice
     1.2.8, mouse model, ensemble; propagate_angles, then enforce_index_spacing), moved at random before packaging
     so that no setting can simply be accepted: SD 150 um in AP, 150 um in-plane position (each axis), 2 deg each
     cutting angle, 2 deg in-plane rotation, 4 % width and 4 % height, each draw capped at 2 SD, an independent
     draw for each expert. The experts set both cutting angles on every section and stored each one.
  2. gt_tool.html (in a browser), on the QuickNII file: each piece of tissue can be moved, rotated and scaled with its
     own part of the atlas, cut apart along a line (for example between hemispheres), and warped through points.
     The plane is fixed in QuickNII, never by warping. Each section gets a confidence and a list of the pieces that
     could not be placed. The comparison uses the plane, piece moves and cuts, without the warp.
  3. The tool saves a results file per expert; gt_results_check.py checks one, gt_results_read.py reads one.

The tool shares no code with FathomScan or DEPTH: it holds the QuickNII cut of the Allen CCFv3 2017 25-um
annotation (BrainGlobe allen_mouse_25um v1.2), a rigid move and scale per piece, and a smooth warp through points
(Gaussian).

Files
  gt_tool.html          the placement tool
  gt_tool_prepare.py    makes the tool's data
  make_packages.py      makes each expert's package (sections, starting series, piece views, tool, instructions)
  piece_entries.py      one image per piece, for sections whose pieces lie apart (QuickNII / VisuAlign route)
  pieces_start.py       QuickNII files for those piece images
  tilt_table.py         each section's cutting tilts beside its neighbours', for judging face-down sections

The experts' results files are not included. figures/analysis/e8_distances.py turns them into
outputs/experiments/E8_gt1/e8_distances.json.
