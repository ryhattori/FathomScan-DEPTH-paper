"""Stitch a tile set offline with Fiji, as a Micro-Manager user would, and time it.

    python fiji_stitch.py <tiles_dir> <out_dir> [stage]

`stage`: place every tile at its stage position, with no overlap computation
(each channel fused straight from TileConfiguration_<nm>.txt). The fallback when
the tiles do not form one connected grid - Fiji's optimisation pins each
disconnected island at (0, 0), so islands pile up on top of one another (seen
2 Oct 2026 with Launcher's whole slide, 46 of 168 fields imaged).

<tiles_dir> holds r###_c###_ch<nm>.tif tiles and a records.json with each
tile's stage x, y (um). Fiji's Grid/Collection stitching (Preibisch et al.
2009), headless: tile positions from the stage coordinates at the calibrated
pixel size (image x = stage x, image y = -stage y, as the camera sits), overlaps
computed and globally optimised on 385 nm, and those registered positions
reused for 473 and 568 nm; linear blending; each channel written to disk.
Times are measured inside Fiji around each stitching call (so Fiji's own
start-up is excluded), and the wall time per call is kept as well.
"""
import json
import re
import subprocess
import sys
import time
from pathlib import Path

FIJI = Path(r"C:\Users\USER\Downloads\benchmark-tools\fiji\Fiji\fiji-windows-x64.exe")
TILES = Path(sys.argv[1]).resolve()
OUT = Path(sys.argv[2]).resolve()
OUT.mkdir(parents=True, exist_ok=True)
UPP = (1.6901, 1.6897)                      # um per pixel, X and Y, calibrated (FathomScan)
CHANNELS = ("385", "473", "568")

recs = json.loads((TILES / "records.json").read_text())["records"]
pos = {}
for r in recs:
    pos.setdefault((r["row"], r["col"]), (r["x"], r["y"]))
x0 = min(p[0] for p in pos.values())
y1 = max(p[1] for p in pos.values())


def write_config(channel, positions_px=None, name=None):
    lines = ["# Define the number of dimensions we are working on", "dim = 2", "",
             "# Define the image coordinates"]
    for (row, col), (x, y) in sorted(pos.items()):
        fn = f"r{row:03d}_c{col:03d}_ch{channel}.tif"
        if positions_px is None:
            px, py = (x - x0) / UPP[0], (y1 - y) / UPP[1]
        else:
            px, py = positions_px[f"r{row:03d}_c{col:03d}"]
        lines.append(f"{fn}; ; ({px:.3f}, {py:.3f})")
    path = TILES / (name or f"TileConfiguration_{channel}.txt")
    path.write_text("\n".join(lines) + "\n")
    return path.name


def run_fiji(layout, compute, tag):
    macro = OUT / f"stitch_{tag}.ijm"
    opts = (f"type=[Positions from file] order=[Defined by TileConfiguration] "
            f"directory=[{TILES}] layout_file={layout} fusion_method=[Linear Blending] "
            f"regression_threshold=0.30 max/avg_displacement_threshold=2.50 "
            f"absolute_displacement_threshold=3.50 "
            + ("compute_overlap subpixel_accuracy " if compute else "")
            + f"computation_parameters=[Save computation time (but use more RAM)] "
            f"image_output=[Write to disk] output_directory=[{OUT / tag}]")
    (OUT / tag).mkdir(exist_ok=True)
    macro.write_text(
        'setBatchMode(true);\n'
        't0 = getTime();\n'
        f'run("Grid/Collection stitching", "{opts.replace(chr(92), "/")}");\n'
        't1 = getTime();\n'
        'print("STITCH_MS " + (t1 - t0));\n'
        'File.saveString("" + (t1 - t0), "' + str(OUT / f"{tag}.ms").replace("\\", "/") + '");\n')
    t = time.perf_counter()
    p = subprocess.run([str(FIJI), "--headless", "-macro", str(macro)],
                       capture_output=True, text=True, timeout=3600)
    wall = time.perf_counter() - t
    (OUT / f"{tag}.log").write_text(p.stdout + "\n--- stderr ---\n" + p.stderr)
    ms_file = OUT / f"{tag}.ms"
    inside = float(ms_file.read_text()) / 1000.0 if ms_file.exists() else None
    print(f"{tag}: {inside} s inside Fiji, {wall:.1f} s wall (exit {p.returncode})", flush=True)
    return inside, wall


def registered(layout_name):
    """Positions Fiji settled on, from <layout>.registered.txt."""
    reg = TILES / layout_name.replace(".txt", ".registered.txt")
    out = {}
    for line in reg.read_text().splitlines():
        m = re.match(r"(r\d+_c\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    return out


STAGE = len(sys.argv) > 3 and sys.argv[3] == "stage"
timing = {}
if STAGE:
    for ch in CHANNELS:
        timing[ch] = run_fiji(write_config(ch), False, f"ch{ch}")
first = None if STAGE else write_config(CHANNELS[0])
if not STAGE:
    timing[CHANNELS[0]] = run_fiji(first, True, f"ch{CHANNELS[0]}")
    reg = registered(first)
    print(f"{len(reg)} registered positions from {first}", flush=True)
    for ch in CHANNELS[1:]:
        layout = write_config(ch, reg, name=f"TileConfiguration_{ch}_from385.txt")
        timing[ch] = run_fiji(layout, False, f"ch{ch}")
total_inside = sum(v[0] for v in timing.values() if v[0] is not None)
total_wall = sum(v[1] for v in timing.values())
summary = {"fiji": "Fiji (ImageJ 1.54p), Stitching_ 3.1.10, Grid/Collection stitching",
           "tiles": str(TILES), "positions": "stage" if STAGE else "registered on 385 nm",
           "per_channel": {k: {"inside_s": v[0], "wall_s": v[1]} for k, v in timing.items()},
           "total_inside_s": total_inside, "total_wall_s": total_wall}
(OUT / "fiji_timing.json").write_text(json.dumps(summary, indent=1))
print(f"total: {total_inside:.1f} s stitching inside Fiji, {total_wall:.1f} s including Fiji start-up",
      flush=True)
