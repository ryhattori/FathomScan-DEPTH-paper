"""BigStitcher on a FathomScan scan's raw tiles (4 October 2026), for Fig. 4d,e.

    python bigstitcher_register.py <area dir>

BigStitcher (Hörl et al., Nat. Methods 2019; Fiji update site BigStitcher) is run headless on the 385-nm
tiles: the tiles are hard-linked as tile_###.tif (no copy) and the dataset XML is written here (a SpimData
file-map dataset, 1.69 um voxels, each tile at FathomScan's stage-lattice position - the same start as
Fiji and ASHLAR; BigStitcher's own dataset definition fails silently headless), pairwise shifts are computed by
phase correlation at full resolution, links below r = 0.7 or shifting more than 20 px dropped (without
the shift filter five false links of up to 1,145 px survived and pulled most tiles off), and the shifts
optimized globally
(two rounds, unconnected tiles kept on the layout; relative/absolute thresholds 2.5/3.5 px, Fiji's).
Each tile's registered translation is read back from the dataset XML and written as
TileConfiguration_bigstitcher.txt in the same frame as the layout, which
analysis/seam_methods_same_scan.py scores on the seam-straddling frames.
"""
import json
import os
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

FIJI = Path(r"C:\Users\USER\Downloads\benchmark-tools\fiji\Fiji\fiji-windows-x64.exe")
A = Path(sys.argv[1]).resolve()
W = A / "bigstitcher"
W.mkdir(exist_ok=True)


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))     # (x, y)
    return out


layout = read_layout(A / "TileConfiguration_ch385.txt")
keys = sorted(layout)
lines = ["dim=3"]
for i, k in enumerate(keys):
    dst = W / f"tile_{i:03d}.tif"
    if not dst.exists():
        os.link(A / f"r{k[0]:03d}_c{k[1]:03d}_ch385.tif", dst)
    lines.append(f"{i};;({layout[k][0]:.3f}, {layout[k][1]:.3f}, 0.0)")
(W / "tileconfig_start.txt").write_text("\n".join(lines) + "\n")
xml = W / "dataset.xml"
import tifffile
h_, w_ = tifffile.imread(str(W / "tile_000.tif")).shape
fm = "\n".join(f'      <FileMapping view_setup="{i}" timepoint="0" series="0" channel="0">'
               f'<file type="relative">tile_{i:03d}.tif</file></FileMapping>' for i in range(len(keys)))
vs = "\n".join(f'    <ViewSetup><id>{i}</id><name>{i}</name><size>{w_} {h_} 1</size><voxelSize><unit>um</unit>'
               f'<size>1.69 1.69 1.69</size></voxelSize><attributes><illumination>0</illumination>'
               f'<channel>0</channel><tile>{i}</tile><angle>0</angle></attributes></ViewSetup>' for i in range(len(keys)))
tl = "\n".join(f'      <Tile><id>{i}</id><name>{i}</name><location>{layout[k][0]:.3f} {layout[k][1]:.3f} 0.0</location></Tile>'
               for i, k in enumerate(keys))
vr = "\n".join(f'    <ViewRegistration timepoint="0" setup="{i}"><ViewTransform type="affine"><Name>Translation to '
               f'Regular Grid</Name><affine>1.0 0.0 0.0 {layout[k][0]:.3f} 0.0 1.0 0.0 {layout[k][1]:.3f} 0.0 0.0 1.0 0.0'
               f'</affine></ViewTransform><ViewTransform type="affine"><Name>calibration</Name><affine>1.0 0.0 0.0 0.0 '
               f'0.0 1.0 0.0 0.0 0.0 0.0 1.0 0.0</affine></ViewTransform></ViewRegistration>' for i, k in enumerate(keys))
xml.write_text(f"""<?xml version="1.0" encoding="UTF-8"?>
<SpimData version="0.2">
  <BasePath type="relative">.</BasePath>
  <SequenceDescription>
    <ImageLoader format="spimreconstruction.filemap2">
      <imglib2container>ArrayImgFactory</imglib2container>
      <ZGrouped>false</ZGrouped>
      <files>
{fm}
      </files>
    </ImageLoader>
    <ViewSetups>
{vs}
      <Attributes name="illumination"><Illumination><id>0</id><name>0</name></Illumination></Attributes>
      <Attributes name="channel"><Channel><id>0</id><name>0</name></Channel></Attributes>
      <Attributes name="tile">
{tl}
      </Attributes>
      <Attributes name="angle"><Angle><id>0</id><name>0</name></Angle></Attributes>
    </ViewSetups>
    <Timepoints type="pattern"><integerpattern>0</integerpattern></Timepoints>
  </SequenceDescription>
  <ViewRegistrations>
{vr}
  </ViewRegistrations>
  <ViewInterestPoints />
  <BoundingBoxes />
  <PointSpreadFunctions />
  <StitchingResults />
  <IntensityAdjustments />
</SpimData>
""")
wd = str(W).replace("\\", "/")
n = len(keys)
macro = f'''setBatchMode(true);
t0 = getTime();
t1 = getTime();
run("Calculate pairwise shifts ...", "select=[{wd}/dataset.xml] process_angle=[All angles] process_channel=[All channels] process_illumination=[All illuminations] process_tile=[All tiles] process_timepoint=[All Timepoints] method=[Phase Correlation] downsample_in_x=1 downsample_in_y=1 downsample_in_z=1");
run("Filter pairwise shifts ...", "select=[{wd}/dataset.xml] filter_by_link_quality min_r=0.7 max_r=1 filter_by_total_shift_magnitude max_displacement=20");
run("Optimize globally and apply shifts ...", "select=[{wd}/dataset.xml] process_angle=[All angles] process_channel=[All channels] process_illumination=[All illuminations] process_tile=[All tiles] process_timepoint=[All Timepoints] relative=2.500 absolute=3.500 global_optimization_strategy=[Two-Round using metadata to align unconnected Tiles] fix_group_0-0");
File.append("BS_MS " + (getTime() - t1) + " " + (getTime() - t0), "{wd}/progress.txt");
eval("script", "System.exit(0);");
'''
(W / "bigstitcher.ijm").write_text(macro)
t = time.perf_counter()
p = subprocess.run([str(FIJI), "--headless", "-macro", str(W / "bigstitcher.ijm")], capture_output=True,
                   text=True, timeout=7200)
wall = time.perf_counter() - t
(W / "bigstitcher.log").write_text(p.stdout + "\n--- stderr ---\n" + p.stderr)
prog = (W / "progress.txt").read_text() if (W / "progress.txt").exists() else ""
print(prog)
ms = next((line.split()[1:] for line in prog.splitlines() if line.startswith("BS_MS")), None)
print(f"exit {p.returncode}, {wall:.0f} s wall, inside {ms}")

# registered translation of each tile: compose its ViewRegistration affines (applied to the origin)
root = ET.parse(xml).getroot()
pos = {}
for vr in root.iter("ViewRegistration"):
    setup = int(vr.get("setup"))
    M = np.eye(4)
    for vt in vr.findall("ViewTransform"):
        aff = np.array([float(v) for v in vt.find("affine").text.split()]).reshape(3, 4)
        T = np.eye(4)
        T[:3, :] = aff
        M = M @ T
    pos[setup] = M[:3, 3]
# the dataset's calibration scales pixels to um (1.69): the translations are in pixel units of the
# first transform's frame; express them in pixels like the layout
out_lines = ["# BigStitcher registered positions (pixels), FathomScan frame", "dim = 2"]
for i, k in enumerate(keys):
    x, y = pos[i][0], pos[i][1]
    out_lines.append(f"r{k[0]:03d}_c{k[1]:03d}_ch385.tif; ; ({x:.3f}, {y:.3f})")
(A / "TileConfiguration_bigstitcher.txt").write_text("\n".join(out_lines) + "\n")
(W / "bigstitcher_timing.json").write_text(json.dumps({"wall_s": wall, "inside_ms": ms}, indent=1))
print("wrote TileConfiguration_bigstitcher.txt")
