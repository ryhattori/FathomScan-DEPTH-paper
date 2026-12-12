"""Fiji's registration of a FathomScan scan's tiles, without fusing (3-4 October 2026).

    python fiji_register_only.py <area dir> [channel=385]

Grid/Collection stitching as fiji_stitch.py runs it (stage positions at the calibrated pixel size,
image y = -stage y; overlaps computed with sub-pixel accuracy and globally optimised; the same
thresholds), but with fusion off: Fiji only writes TileConfiguration_<nm>.registered.txt, so a
whole slide costs no disk. Used to score Fiji's placement on the same seams and ground truth as
FathomScan's (analysis/seam_methods_same_scan.py).
"""
import json
import subprocess
import sys
import time
from pathlib import Path

FIJI = Path(r"C:\Users\USER\Downloads\benchmark-tools\fiji\Fiji\fiji-windows-x64.exe")
A = Path(sys.argv[1]).resolve()
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
CH = OPTS.get("channel", "385")
UPP = (1.6901, 1.6897)                       # um per pixel, X and Y, calibrated (as fiji_stitch.py)

acq = json.loads((A / "acquisition.json").read_text())
pos = {(t["row"], t["col"]): (t["x_um"], t["y_um"]) for t in acq["grid"]["tiles"]}
x0 = min(p[0] for p in pos.values())
y1 = max(p[1] for p in pos.values())
lines = ["# Define the number of dimensions we are working on", "dim = 2", "", "# Define the image coordinates"]
for (row, col), (x, y) in sorted(pos.items()):
    lines.append(f"r{row:03d}_c{col:03d}_ch{CH}.tif; ; ({(x - x0) / UPP[0]:.3f}, {(y1 - y) / UPP[1]:.3f})")
layout = f"TileConfiguration_{CH}.txt"
(A / layout).write_text("\n".join(lines) + "\n")

opts = (f"type=[Positions from file] order=[Defined by TileConfiguration] "
        f"directory=[{A}] layout_file={layout} "
        f"fusion_method=[Do not fuse images (only write TileConfiguration)] "
        f"regression_threshold=0.30 max/avg_displacement_threshold=2.50 "
        f"absolute_displacement_threshold=3.50 compute_overlap subpixel_accuracy "
        f"computation_parameters=[Save computation time (but use more RAM)] "
        f"image_output=[Write to disk] output_directory=[{A}]")
macro = A / "fiji_register_only.ijm"
macro.write_text('setBatchMode(true);\n'
                 't0 = getTime();\n'
                 f'run("Grid/Collection stitching", "{opts.replace(chr(92), "/")}");\n'
                 'print("STITCH_MS " + (getTime() - t0));\n')
t = time.perf_counter()
p = subprocess.run([str(FIJI), "--headless", "-macro", str(macro)], capture_output=True, text=True, timeout=3600)
(A / "fiji_register_only.log").write_text(p.stdout + "\n--- stderr ---\n" + p.stderr)
reg = A / layout.replace(".txt", ".registered.txt")
print(f"exit {p.returncode}, {time.perf_counter() - t:.0f} s wall; registered layout: {reg.exists()}")
for line in p.stdout.splitlines():
    if "STITCH_MS" in line:
        print(line)
