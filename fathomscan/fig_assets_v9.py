"""Image assets for the draft-9 schematics (Fig. 1a,b and Fig. 4a), from run E (16 Oct 2026, 78df9ec + DEPTH 0.3.0):
the four stitched slides (merged, decimated), section 1's DEPTH reading (the canvas the network saw and its outputs),
crops of the atlas window and the 3D explorer, and the run's timeline from its log.
    python fig_assets_v9.py   -> figures/v9/assets/*.npy, timeline_runE.json"""
import glob
import json
import pickle
import re
from datetime import datetime
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / "v9" / "assets"
RUN = Path(r"C:\FathomScan-tmp\round2_runs\speed_E")
SCAN = RUN / "scans" / "scan_20261016_203545"
SNAP = Path(r"C:\FathomScan-tmp\snapshot_E")
OUT.mkdir(parents=True, exist_ok=True)


def stretch(a, lo=1, hi=99.7):
    v = a[a > 0]
    p0, p1 = np.percentile(v, [lo, hi]) if v.size else (0, 1)
    return np.clip((a - p0) / max(p1 - p0, 1e-6), 0, 1)


# ---- the four slides, merged 385 (cyan) / 473 (green) / 568 (red), every 12th pixel (20 um)
for s in range(1, 5):
    chans = {}
    for ch in ("385", "473", "568"):
        m = tifffile.memmap(str(SCAN / f"slot{s}" / f"stitched_ch{ch}.tif"), mode="r")
        chans[ch] = stretch(np.asarray(m[::12, ::12], np.float32))
    c, g, r = chans["385"], chans["473"], chans["568"]
    rgb = np.stack([np.clip(0.9 * r, 0, 1), np.clip(0.8 * g + 0.6 * c, 0, 1), np.clip(0.9 * c, 0, 1)], -1)
    np.save(OUT / f"slide{s}_rgb.npy", (rgb * 255).astype(np.uint8))
    print("slide", s, rgb.shape)

# ---- section 24's reading (slide 2, AP 6.0 mm, hemispheres apart): the kept DEPTH reading of slot 2
best = None
for f in sorted(glob.glob(str(SNAP / "slot2" / "atlas_cache" / "depth_*.pkl"))):
    r = pickle.load(open(f, "rb"))[0]
    if best is None and abs(r["plane"]["ap_c"] - 6005.0) < 3:
        best = r
r = best
raw = r["raw6"].astype(np.float32)
M = r["M"]
canvas = np.zeros((512, 512), np.float32)
yy, xx = np.mgrid[0:512, 0:512]
sx = (xx - M[0, 2]) / M[0, 0]
sy = (yy - M[1, 2]) / M[1, 1]
ok = (sx >= 0) & (sy >= 0) & (sx < raw.shape[1] - 1) & (sy < raw.shape[0] - 1)
canvas[ok] = raw[sy[ok].astype(int), sx[ok].astype(int)]
np.save(OUT / "s1_canvas.npy", (stretch(canvas, 1, 99.5) * 255).astype(np.uint8))
np.save(OUT / "s1_raw.npy", (stretch(raw, 1, 99.5) * 255).astype(np.uint8))
p = r["pred"]
np.savez(OUT / "s1_pred.npz", ccf=p["ccf"], log_b=p["log_b"], tissue=p["tissue"], tissue_fine=p["tissue_fine"],
         side=p["side_aux"], cells=r["cells"])
print("section 24 reading:", r["plane"])

# ---- crops of the window screenshots (pixels of the 1560 x 960 and 1680 x 1000 grabs)
from PySide6.QtGui import QGuiApplication, QImage  # noqa: E402
app = QGuiApplication.instance() or QGuiApplication([])
for name, src, box in (("win_section", "atlas_window.png", (362, 188, 712, 530)),
                       ("explorer_3d", "explorer_3d.png", (600, 545, 470, 380)),
                       ("explorer_coronal", "explorer_3d.png", (4, 45, 550, 400))):
    im = QImage(str(RUN / src)).copy(*box).convertToFormat(QImage.Format_RGB888)
    a = np.frombuffer(im.constBits(), np.uint8).reshape(im.height(), im.bytesPerLine())[:, :im.width() * 3]
    np.save(OUT / f"{name}.npy", a.reshape(im.height(), im.width(), 3).copy())
# Fig. 1a's 3D brain since 20 Oct: the whole-brain run of 19 Oct 2026 (89 sections, olfactory bulb to cerebellum;
# its screenshot made by scratchpad wholebrain_show.py, the same 1680 x 1000 explorer layout), as in Fig. 6b,c
im = QImage(str(OUT / "wholebrain_1019_explorer_3d.png")).copy(600, 545, 470, 380).convertToFormat(QImage.Format_RGB888)
a = np.frombuffer(im.constBits(), np.uint8).reshape(im.height(), im.bytesPerLine())[:, :im.width() * 3]
np.save(OUT / "explorer_3d_wholebrain.npy", a.reshape(im.height(), im.width(), 3).copy())

# ---- the timeline, seconds from the click
log = (RUN / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace").splitlines()


def t(line):
    return datetime.strptime(line[:23], "%Y-%m-%d %H:%M:%S,%f")


t0 = t(next(x for x in log if "find the tissue in the slide holder" in x))
ev = {"survey_end": None, "written": [], "prepared": [], "scan_end": None, "open": None, "placed": None, "built": None}
for x in log:
    if "find the tissue: areas set" in x:
        ev["survey_end"] = (t(x) - t0).total_seconds()
    elif "Stitched images written" in x:
        ev["written"].append((t(x) - t0).total_seconds())
    elif '{"prepared"' in x:
        ev["prepared"].append((t(x) - t0).total_seconds())
    elif "scan finished:" in x:
        ev["scan_end"] = (t(x) - t0).total_seconds()
    elif "slide(s) opened in" in x:
        ev["open"] = (t(x) - t0).total_seconds()
    elif re.search(r"sections placed with DEPTH in", x):
        ev["placed"] = (t(x) - t0).total_seconds()
    elif "rebuilt in 3D" in x:
        ev["built"] = (t(x) - t0).total_seconds()
spans = []
for s in range(1, 5):
    recs = [json.loads(x) for x in open(SCAN / f"slot{s}" / "records.jsonl")]
    ts = [datetime.fromisoformat(q["timestamp"]) for q in recs]
    spans.append(((min(ts) - t0).total_seconds(), (max(ts) - t0).total_seconds()))
ev["slide_scan"] = spans
json.dump(ev, open(OUT / "timeline_runE.json", "w"), indent=1)
print(json.dumps(ev))

# ---- DEPTH's own pieces of section 1 (place_readings, debug: the piece of every canvas cell)
from depth_registration import place_readings  # noqa: E402
res = place_readings({1: best}, series="none", debug=True, linear_fit=False)
e = res["slices"][0]
pc = np.array(e["_debug"]["piece_cells"])
np.save(OUT / "s1_piece_cells.npy", pc)
print("pieces:", np.unique(pc, return_counts=True), [p_.get("side") for p_ in e.get("pieces", [])])
