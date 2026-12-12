"""Seam placement in each tool's delivered image, against seam-straddling reference frames.

    python headtohead_seams.py <seam_reference dir>

The reference frames (experiments/seam_reference.py, taken after every run, laser off, at
FathomScan's in-focus heights) are single exposures centred on each seam of the grid. Each
tool's delivered image is scored with the same code (seam_truth.py): register the frame's two
sides against the image around that seam; if the image placed the two fields correctly, both
sides land at the same offset, and the difference is the seam's placement error as delivered.

  FathomScan              its own stitched file (the run the frames were taken for)
  Micro-Manager + AF      Fiji Grid/Collection, registered (fiji/)
  Zaber Launcher, no AF   Fiji Grid/Collection, registered (fiji/)
  Zaber Launcher + AF     Fiji at the stage positions (fiji_stage/): with most fields skipped the
                          tiles form islands, which Fiji's registration piles at the origin

A side with too little texture against the image (normalised cross-correlation < 0.5) is not
scored - which out-of-focus images fail more often; the count scored is reported with the
errors. Writes analysis/headtohead_seams.json.
"""
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
REF = Path(sys.argv[1]).resolve()
PY = sys.executable
TOOLS = [
    ("FathomScan", []),
    ("Micro-Manager + AF", [f"fused={H / 'micromanager' / 'fiji' / 'ch385' / 'img_t1_z1_c1'}",
                            f"fused_layout={H / 'micromanager' / 'tiles' / 'TileConfiguration_385.registered.txt'}"]),
    ("Zaber Launcher, no AF", [f"fused={H / 'launcher_noaf' / 'fiji' / 'ch385' / 'img_t1_z1_c1'}",
                               f"fused_layout={H / 'launcher_noaf' / 'tiles' / 'TileConfiguration_385.registered.txt'}"]),
    ("Zaber Launcher + AF", [f"fused={H / 'launcher_af' / 'fiji_stage' / 'ch385' / 'img_t1_z1_c1'}",
                             f"fused_layout={H / 'launcher_af' / 'tiles' / 'TileConfiguration_385.txt'}"]),
]
out = {}
for i, (tool, args) in enumerate(TOOLS):
    name = f"seam_truth_h2h_{i}.json"
    if any(not Path(a.split("=", 1)[1]).exists() for a in args):
        print(f"{tool}: inputs missing, skipped")
        continue
    p = REF / name
    if not p.exists():                                  # a rerun resumes: tools already scored are kept
        r = subprocess.run([PY, str(HERE / "seam_truth.py"), str(REF), *args, f"out={name}"],
                           capture_output=True, text=True)
        print(f"== {tool}\n{r.stdout[-900:]}{r.stderr[-600:]}", flush=True)
    if not p.exists():
        continue
    d = json.loads(p.read_text())
    seams = d["seams"]
    errs = [((s["fathomscan_err_um"][0] ** 2 + s["fathomscan_err_um"][1] ** 2) ** 0.5, s["kind"])
            for s in seams if "fathomscan_err_um" in s]
    out[tool] = {"seams": len(seams), "scored": len(errs), "errors_um": [e for e, _ in errs],
                 "kinds": [k for _, k in errs], "summary": d["summary"].get("fathomscan_err_um"),
                 "truth_file": name}
(HERE / "headtohead_seams.json").write_text(json.dumps(out, indent=1))
for tool, v in out.items():
    s = v["summary"] or {}
    print(f"{tool:24s} scored {v['scored']:3d}/{v['seams']:3d} seams, median {s.get('median_um', float('nan')):.2f} um, "
          f"p90 {s.get('p90_um', float('nan')):.2f} um")
