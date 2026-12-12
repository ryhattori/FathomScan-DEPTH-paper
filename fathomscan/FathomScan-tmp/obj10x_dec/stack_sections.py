"""Focus ground truth for the VS120 comparison (1 Dec 2026): z-stacks at 10x over the three red sections of one slide.

    python stack_sections.py <B1..B4> <slot 2|3> <our 10x run tag> [sections=1,2,3] [half=25] [step=1] [dry=1]

Each red section (E1_VS120_overviews/B1-B4_10x_regions.json, boxes in the 12 Oct 4x scan's pixels) is found on the
slide as it lies now: its October stage box, moved by the slot difference, then by the slide's reseating shift - the
October 4x overview and our 10x run's stitched DAPI, both laid out in stage coordinates at 40 um/px, phase-correlated.
Every field of our 10x run whose centre lies in the section's box is stacked: DAPI (385 nm, 3 ms, full LED, 2x2 binning)
from its scanned focus height - `half` to + `half` um in `step` um, approached from below, the lamp lit per frame. Saved
per field as uint16 .npy at half resolution (planes, 750, 1024) with a json of heights and positions.
Under guard10x (focus 23500-24480 um, X 35000-94000, Y <= GUARD_Y_MAX, no homing, no laser). dry=1: plan only."""
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "C:/Users/USER/FathomScan")
import guard10x  # noqa: E402

OCT = "E:/Ryoma/FathomScan-data/tmp_from_C_20261021/brain_fast_oct12/scan_20261012_210845"
REG = "C:/Users/USER/FathomScan-paper/experiments/E1_VS120_overviews/B1-B4_10x_regions.json"
RUNS = ["C:/FathomScan-tmp/obj10x_dec_runs", "E:/Ryoma/FathomScan-data/obj10x_dec_runs"]
SLOT_UM = 31875.0
GRID_UM = 40.0

slide, slot, run = sys.argv[1], int(sys.argv[2]), sys.argv[3]
OPTS = dict(a.split("=", 1) for a in sys.argv[4:])
k_oct = int(slide[1])                                   # 12 Oct slot = slide number
pick = [int(v) for v in OPTS.get("sections", "1,2,3").split(",")]
HALF, STEP = float(OPTS.get("half", 25)), float(OPTS.get("step", 1))


def tile_fit(folder, fov_um, um_per_px):
    """stage (x, y) of stitched pixel (col, row): a least-squares affine fit over the tiles."""
    pos = {}
    for line in open(f"{folder}/TileConfiguration_ch385.txt"):
        m = re.match(r"\s*(\S+?)_ch385\.tif\s*;\s*;\s*\(\s*([-\d.e]+)\s*,\s*([-\d.e]+)", line)
        if m:
            pos[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    rec = {r["tile"]: r for r in json.load(open(f"{folder}/acquisition.json"))["records"] if r["channel"] == "385"}
    w, h = fov_um[0] / um_per_px, fov_um[1] / um_per_px
    P = np.array([(pos[t][0] + w / 2, pos[t][1] + h / 2) for t in pos if t in rec])
    S = np.array([(rec[t]["actual_x_um"], rec[t]["actual_y_um"]) for t in pos if t in rec])
    G = np.c_[P, np.ones(len(P))]
    mx, *_ = np.linalg.lstsq(G, S[:, 0], rcond=None)
    my, *_ = np.linalg.lstsq(G, S[:, 1], rcond=None)
    return mx, my, rec


def to_stage_grid(img, step, mx, my, box):
    """img (overview, `step` stitched px per px) resampled onto a stage grid of GRID_UM over box (x0, y0, x1, y1)."""
    from scipy.ndimage import map_coordinates
    x0, y0, x1, y1 = box
    X, Y = np.meshgrid(np.arange(x0, x1, GRID_UM), np.arange(y0, y1, GRID_UM))
    M = np.array([[mx[0], mx[1]], [my[0], my[1]]])
    inv = np.linalg.inv(M)
    px = inv[0, 0] * (X - mx[2]) + inv[0, 1] * (Y - my[2])
    py = inv[1, 0] * (X - mx[2]) + inv[1, 1] * (Y - my[2])
    return map_coordinates(img, [py / step, px / step], order=1, cval=0.0)


from PySide6.QtGui import QGuiApplication  # noqa: E402
app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402
import tifffile  # noqa: E402

# --- October: the red sections' stage boxes
osl = A.Slide.from_folder(f"{OCT}/slot{k_oct}", turn=0)
omx, omy, _ = tile_fit(f"{OCT}/slot{k_oct}", (3532.8, 2587.5), osl.um_per_px)
reg = json.load(open(REG))[slide]
dx_slot = (slot - k_oct) * SLOT_UM


def oct_box_stage(b):
    r0, c0, r1, c1 = b
    pts = [(omx @ (c, r, 1.0), omy @ (c, r, 1.0)) for c in (c0, c1) for r in (r0, r1)]
    return (min(p[0] for p in pts), min(p[1] for p in pts), max(p[0] for p in pts), max(p[1] for p in pts))


# --- now: our 10x run
folder = next(str(p) for r in RUNS for p in Path(r).glob(f"{run}/scans/scan_*/area1"))
nmx, nmy, nrec = tile_fit(folder, (1413.12 * 0.983242, 1035.0 * 0.983242 * 1.00023), 0.6789)
# the reseating shift: both overviews on one stage grid
ov_o, st_o = osl.overview("385", 1400)
nimg = tifffile.imread(f"{folder}/stitched_ch385.tif")
st_n = 16
ov_n = nimg[::st_n, ::st_n].astype(np.float32)
xs = [r["actual_x_um"] for r in nrec.values()]
ys = [r["actual_y_um"] for r in nrec.values()]
box = (min(xs) - 2000, min(ys) - 2000, max(xs) + 2000, max(ys) + 2000)
omx_s = omx.copy(); omx_s[2] += dx_slot                 # October's layout moved to this slot
a = to_stage_grid(np.asarray(ov_o, np.float32), st_o, omx_s, omy, box)
b = to_stage_grid(ov_n, st_n, nmx, nmy, box)
from skimage.registration import phase_cross_correlation  # noqa: E402
norm = lambda z: (z - np.median(z[z > 0])) / (z.std() + 1e-6) * (z > 0)
shift, err, _ = phase_cross_correlation(norm(b), norm(a), upsample_factor=4)
sy, sx = shift * GRID_UM                                  # stage um: now = October + slot + (sx, sy)
print(f"{slide} in slot {slot}: reseating shift x {sx:+.0f} um, y {sy:+.0f} um (registration error {err:.3f})", flush=True)

plans = []
for n in pick:
    x0, y0, x1, y1 = oct_box_stage(reg["zstack_boxes_px_fullres"][n - 1])
    x0, x1, y0, y1 = x0 + dx_slot + sx, x1 + dx_slot + sx, y0 + sy, y1 + sy
    fields = [r for r in nrec.values() if x0 <= r["actual_x_um"] <= x1 and y0 <= r["actual_y_um"] <= y1]
    fields.sort(key=lambda r: (r["row"], r["col"] if r["row"] % 2 == 0 else -r["col"]))
    plans.append((n, (round(x0), round(y0), round(x1), round(y1)), fields))
    print(f"  section {n}: stage box {plans[-1][1]}, {len(fields)} fields, scanned focus "
          f"{min(f['actual_z_um'] for f in fields):.1f}-{max(f['actual_z_um'] for f in fields):.1f} um", flush=True)
if OPTS.get("dry") == "1":
    sys.exit(0)

# --- stacks
guard10x.install()
from fathomscan.camera import Camera  # noqa: E402
from fathomscan.hardware import ChannelSpec, Scope  # noqa: E402
OUT = Path(f"C:/FathomScan-tmp/obj10x_dec_stacks/{slide}_{time.strftime('%Y%m%d_%H%M%S')}")
OUT.mkdir(parents=True)
s = Scope(port="COM3", auto_home=False)
s.connect(use_autofocus=False)
cam = Camera(); cam.open()
spec = ChannelSpec("385", 1, 1, 1.0, 3000.0)
log = {"slide": slide, "slot": slot, "run": run, "shift_um": [float(sx), float(sy)], "half_um": HALF, "step_um": STEP, "sections": []}
try:
    cam.configure(exposure_us=3000.0, gain_db=0.0)
    cam.set_binning(2)
    cam.start()
    zs_rel = np.arange(-HALF, HALF + 1e-6, STEP)
    for n, sbox, fields in plans:
        sec = {"section": n, "stage_box": [int(v) for v in sbox], "fields": []}
        t0 = time.monotonic()
        for f in fields:
            zc = float(f["actual_z_um"])
            s.move_focus(zc - HALF - 5.0)                   # from below, past backlash
            s.move_xy(f["actual_x_um"], f["actual_y_um"])
            planes, zr = [], []
            for dz in zs_rel:
                s.move_focus(zc + dz)
                s.select_channel(spec)
                fr = cam.grab()
                s.channel_off(spec)
                planes.append(fr.reshape(fr.shape[0] // 2, 2, fr.shape[1] // 2, 2).mean(axis=(1, 3)).astype(np.uint16))
                zr.append(round(s.position_um()[2], 2))
            np.save(OUT / f"s{n}_{f['tile']}.npy", np.stack(planes))
            sec["fields"].append({"tile": f["tile"], "x_um": float(f["actual_x_um"]), "y_um": float(f["actual_y_um"]),
                                  "scan_z_um": float(zc), "z_um": [float(v) for v in zr]})
        sec["seconds"] = round(time.monotonic() - t0, 1)
        log["sections"].append(sec)
        json.dump(log, open(OUT / "stacks.json", "w"), indent=1)
        print(f"  section {n}: {len(fields)} fields stacked in {sec['seconds']:.0f} s", flush=True)
finally:
    try:
        cam.stop()
    except Exception:  # noqa: BLE001
        pass
    cam.close()
    s.close()
    (OUT / "guard_log.txt").write_text("\n".join(guard10x.guard4x.LOG))
print("saved", OUT)
