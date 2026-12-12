"""Damaged sections per scanned brain, by the E8 rule: a section is damaged when its
tissue lies in >= 2 pieces of >= 2 mm2. Pieces found from the image alone exactly as the gt_1 GT export did
(C:/FathomScan-tmp/remaining/gt_pieces.py), plus: a piece counts only when >= half of it is inside the
section's own box (not the margin), and small uniformly bright pieces (the printed slide label) are dropped. A
screen for choosing a brain: neighbouring-section slivers can still count; check flagged sections by eye. The section's box on the slide, DAPI at 10 um, margin 300 um, the slide's
tissue level, holes filled, specks < 0.02 mm2 dropped. Reads only images and section boxes (no placement, no score).
argv: label folder_with_slotN_or_areaN ...   (one label + folder per brain); writes experiments/damage_survey/."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
import score_e8_gt1 as S  # noqa: E402  (sets up the fathomscan / depth_gui imports)
A = S.A

OUT = S.E8.parent / "damage_survey"
UM, MARGIN_UM, MIN_MM2, BIG_MM2 = 10.0, 300.0, 0.02, 2.0
res = json.loads((OUT / "damage_survey.json").read_text()) if (OUT / "damage_survey.json").exists() else {}
for label, folder in zip(ARGS[::2], ARGS[1::2]):
    regs = sorted([p for p in Path(folder).iterdir() if (p / "atlas_registration.json").exists()])
    secs_out = []
    for k, rf in enumerate(regs, 1):
        try:
            slide, secs, _an, _ = A.load_registration(rf / "atlas_registration.json")
            level = A.slide_tissue_level(slide, "385")
        except Exception as e:  # noqa: BLE001
            print(label, rf.name, "unreadable:", e, flush=True)
            continue
        for s in sorted(secs, key=lambda s: s.number):
            if not s.enabled:
                continue
            sec = A.real_section(s)
            try:
                img, upx = A.section_image(slide, A.Section(sec.number, tuple(sec.box)), "385", UM,
                                           margin_um=MARGIN_UM, average=True)
            except Exception as e:  # noqa: BLE001
                print(label, rf.name, s.number, "no image:", e, flush=True)
                continue
            t = A.tissue_mask(img, upx, level=level)
            t = np.zeros(img.shape, bool) if t is None else A._fill_holes(t)
            lab, n = ndimage.label(t)
            # a piece belongs to this section when at least half of it lies inside the section's own box (the
            # 300-um margin around the box can hold slivers of the neighbouring sections)
            mpx = int(round(MARGIN_UM / upx))
            inside = np.zeros(lab.shape, bool)
            inside[mpx:lab.shape[0] - mpx, mpx:lab.shape[1] - mpx] = True
            tot = np.bincount(lab.ravel(), minlength=n + 1)[1:]
            ins = np.bincount(lab[inside].ravel(), minlength=n + 1)[1:]
            own = (ins >= 0.5 * tot)
            # the slide's printed label reads as tissue: small, uniformly bright pieces (p10/p90 >= 0.5, < 8 mm2)
            im = np.asarray(img, np.float32)
            for j in range(n):
                if own[j] and tot[j] * (upx / 1000.0) ** 2 < 8.0:
                    v = im[lab == j + 1]
                    if np.percentile(v, 10) >= 0.5 * np.percentile(v, 90):
                        own[j] = False
            sizes = np.sort(tot[own] * (upx / 1000.0) ** 2)[::-1]
            sizes = [round(float(a), 2) for a in sizes if a >= MIN_MM2]
            big = [a for a in sizes if a >= BIG_MM2]
            secs_out.append({"slide": k, "slot": rf.name, "section": s.number, "pieces_mm2": sizes[:6],
                             "big": len(big), "damaged": len(big) >= 2, "tissue_mm2": round(sum(sizes), 1)})
    nd = sum(x["damaged"] for x in secs_out)
    res[label] = {"folder": folder, "sections": len(secs_out), "damaged": nd, "rows": secs_out}
    print(f"{label}: {len(secs_out)} sections, {nd} damaged:",
          [f"{x['slide']}/{x['section']}" for x in secs_out if x["damaged"]], flush=True)
    (OUT / "damage_survey.json").write_text(json.dumps(res, indent=1))
