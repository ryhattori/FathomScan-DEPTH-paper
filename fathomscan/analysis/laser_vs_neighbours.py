"""Predicting a field's focus: from the laser lock, or from its neighbours?

Scans that locked the HL04 at EVERY field and then ran a full image sweep
record both heights per field: the lock (final z minus the sweep's move) and
the image-sharpest plane (final z). For each field, predict the sharp plane
from the neighbours scanned before it, two ways:
  absolute:  mean sharp-plane height of those neighbours
  via lock:  this field's lock + the neighbours' mean (sharp - lock) offset
and compare with what the sweep then measured.
"""
import json, statistics as st
from pathlib import Path
root = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope")
out = {"scans": [], "abs": [], "lock": []}
for acq in sorted(list(root.glob("scan_*/acquisition.json")) + list(root.glob("scan_*/*/acquisition.json"))):
    try:
        j = json.loads(acq.read_text())
    except Exception:
        continue
    c = j.get("config", {})
    recs = j.get("records", [])
    if not recs or not c.get("fine_focus"):
        continue
    if (c.get("laser_af_mode") or "every") != "every" or not c.get("autofocus"):
        continue
    fields = {}
    for r in recs:
        if r["tile"] in fields:
            continue
        det = (r.get("autofocus_detail") or "").lower()
        shift = r.get("fine_focus_shift_um")
        fdet = (r.get("fine_focus_detail") or "")
        # A target must have BOTH heights measured: a laser lock, and a sweep
        # that found its own peak ("moved"); a trusted field's height is a
        # prediction, not a measurement.
        if "in range" not in det or shift is None or "moved" not in fdet or "NOT moved" in fdet:
            fields[r["tile"]] = None          # no lock, or the sweep did not measure
            continue
        z = float(r["actual_z_um"])
        fields[r["tile"]] = dict(row=r["row"], col=r["col"], z=z, lock=z - float(shift))
    order = [t for t in fields]            # acquisition order
    good = {t: f for t, f in fields.items() if f}
    if len(good) < 10:
        continue
    ea, el = [], []
    seen = []
    for t in order:
        f = fields[t]
        if f is None:
            continue
        nb = [g for g in seen if abs(g["row"] - f["row"]) <= 1 and abs(g["col"] - f["col"]) <= 1]
        if nb:
            pa = st.mean(g["z"] for g in nb)
            pl = f["lock"] + st.mean(g["z"] - g["lock"] for g in nb)
            ea.append(pa - f["z"]); el.append(pl - f["z"])
        seen.append(f)
    if len(ea) < 10 or max(abs(e) for e in el) == 0:
        continue
    # A lock that "predicts" half the fields exactly is not a measurement: in
    # that run the sweep's move was recorded against the wrong origin.
    if sum(1 for e in el if abs(e) < 1e-6) > len(el) / 3:
        print("skipped (degenerate lock record):", acq.parent.name)
        continue
    name = str(acq.parent.relative_to(root))
    out["scans"].append(dict(scan=name, fields=len(good), predicted=len(ea),
                             abs_med=round(st.median(abs(e) for e in ea), 2),
                             lock_med=round(st.median(abs(e) for e in el), 2),
                             abs_max=round(max(abs(e) for e in ea), 1), lock_max=round(max(abs(e) for e in el), 1)))
    out["abs"] += ea; out["lock"] += el
    print(out["scans"][-1])
if out["abs"]:
    a = sorted(abs(e) for e in out["abs"]); l = sorted(abs(e) for e in out["lock"])
    print("POOLED n", len(a), "abs median", round(st.median(a), 2), "p90", round(a[int(.9*len(a))], 2),
          "| via lock median", round(st.median(l), 2), "p90", round(l[int(.9*len(l))], 2), "max", round(l[-1], 1))
Path("laser_vs_neighbours.json").write_text(json.dumps(out, indent=1))
