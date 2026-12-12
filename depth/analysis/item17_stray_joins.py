"""DEPTH-paper-data item 17: the grouping as the pipeline leaves it - item 11's fathomscan_model
(FathomScan's found pieces grouped by the slide model) followed by atlas.stray_joins as 'Place automatically' runs it.

Per series: each slide's found pieces grouped (GROUP_BY_MODEL), the sections made series items numbered on from slide
to slide (atlas.series_items, slides in scan order), then stray_joins(items, '385', 'order', 0.0, 0) - the app's
defaults; its joins applied as atlaswindow._join_strays applies them (join_sections, the joined section in the
target's place, the stray removed, the slide renumbered), and stray_joins run again on the result until it returns
none, as the app re-runs Place automatically after joining. Scored as item 11 (item11_grouping.score_detail).

Series: a lab scan's slides together (slot1 then slot4; area1 then area4); an Allen slide on its own.

    python analysis/item17_stray_joins.py dump_dir item11_sections.json out_dir [set ...]
(env: FathomScan 99b3ed1 and DEPTH 0.5.0 on the path, DEPTH's models installed; no torch.)
"""
import json
import sys
import tempfile
import time
import types
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import item11_grouping as I11  # noqa: E402
from item11_grouping import RT, A, SLIDES, PX_UM, score_detail, to_truth_grid, as_16bit  # noqa: E402

CH = "385"
MAX_ROUNDS = 10


def series_plan(dump):
    meta = json.loads((SLIDES / "slides.json").read_text())["truth"]
    real = sorted(f.stem for f in (dump / "real").glob("*.npz"))
    scans = {}
    for s in real:
        scans.setdefault(s.rsplit("_", 1)[0], []).append(s)
    plan = []
    for scan, slides in sorted(scans.items()):
        part = {meta[s]["part"] for s in slides}
        assert len(part) == 1, scan
        setname = "real_held_out" if part == {"held-out"} else "real_tuning"
        plan.append((setname, scan, [dump / "real" / f"{s}.npz" for s in sorted(slides)]))
    for f in sorted((dump / "allen_test_v3").glob("*.npz")):
        plan.append(("allen_test_v3", f.stem, [f]))
    return plan, meta


def boxes(sec):
    s = A.real_section(sec)
    return [pc.box for pc in s.pieces] if s.pieces else [s.box]


def truth_of(img16, secs_boxes, um, truth, ign):
    """The truth section most of this one found section's pixels lie in (-1: glass / unsure), and its share."""
    pm, _ = RT.targets(img16.astype(np.float32), [secs_boxes], um)
    pm = to_truth_grid(pm, um, truth.shape)
    m = (pm == 0) & ~ign & (truth >= 0)
    if not m.any():
        return -1, 0.0
    ids, n = np.unique(truth[m], return_counts=True)
    return int(ids[n.argmax()]), float(n.max() / max((pm == 0).sum(), 1))


def run_series(setname, name, files, meta, ref):
    """[(slide stem, img16, um, truth, ign, sections before, sections after)], joins."""
    with tempfile.TemporaryDirectory(prefix="item17_", ignore_cleanup_errors=True) as d:
        entries, info = [], []
        for f in files:
            z = np.load(f)
            truth, ign = z["section"].astype(np.int64), z["ignore"]
            if setname.startswith("real"):
                m = meta[f.stem]
                img16, um = tifffile.imread(SLIDES / m["files"][CH]), m["um_per_px"]
            else:
                img16, um = as_16bit(z["raw"] if "raw" in z.files else z["image"]), PX_UM
            p = Path(d) / f.stem / f"stitched_ch{CH}.tif"           # a folder per slide: its own DEPTH readings
            p.parent.mkdir()
            tifffile.imwrite(str(p), img16)
            slide = A.Slide({CH: p}, um_per_px=um)
            from fathomscan.atlaswindow import OVERVIEW_PX
            ov, step = slide.overview(CH, OVERVIEW_PX)
            found = A.find_sections(ov, step, um)
            A.GROUP_BY_MODEL = True
            secs = A.group_pieces(slide, found, CH)
            before = [boxes(s) for s in secs]
            want = ref.get(setname, {}).get(f.stem, {}).get("fathomscan_model", {}).get("sections")
            same = want is not None and json.loads(json.dumps(before, default=lambda v: v.item())) == want
            entries.append(types.SimpleNamespace(slide=slide, sections=secs))
            info.append(dict(stem=f.stem, img16=img16, um=um, truth=truth, ign=ign, before=before, same=same,
                             n_found=len(found),
                             areas=[round(float(A.real_section(s).area_mm2), 4) for s in secs]))
        joins = []
        for rnd in range(1, MAX_ROUNDS + 1):
            items = A.series_items(entries)
            got = A.stray_joins(items, CH, "order", 0.0, 0)
            med = [float(np.median([A.real_section(s).area_mm2 for s in e.sections])) if e.sections else 0.0
                   for e in entries]                            # each slide's median as stray_joins takes it
            if not got:
                break
            for st, tg in got:                                      # as atlaswindow._join_strays
                e = entries[st.slide_index - 1]
                a, b = A.real_section(st.section), A.real_section(tg.section)
                if not any(s is a for s in e.sections) or not any(s is b for s in e.sections):
                    continue
                k = st.slide_index - 1
                rec = dict(set=setname, series=name, round=rnd, slide=info[k]["stem"], stray_number=st.number,
                           stray_slide_number=a.number, stray_area_mm2=round(float(a.area_mm2), 4),
                           target_number=tg.number, target_slide_number=b.number,
                           target_area_mm2=round(float(b.area_mm2), 4),
                           slide_median_area_mm2=round(med[k], 4),
                           union_share=round((float(a.area_mm2) + float(b.area_mm2)) / max(med[k], 1e-9), 3),
                           stray_boxes=boxes(a), target_boxes=boxes(b))
                joined = A.join_sections(e.slide, [b, a], CH)
                e.sections[next(i for i, s in enumerate(e.sections) if s is b)] = joined
                e.sections.remove(a)
                for i, s in enumerate(e.sections, 1):
                    s.number = i
                joins.append(rec)
        for e, inf in zip(entries, info):
            inf["after"] = [boxes(s) for s in e.sections]
        for e in entries:
            del e.slide
    return info, joins


def main(dump, ref_json, out, *sets):
    dump, out = Path(dump), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    ref = json.loads(Path(ref_json).read_text())
    plan, meta = series_plan(dump)
    if sets:
        plan = [p for p in plan if p[0] in sets]
    rows, per, all_joins, check = [], [], [], []
    t0 = time.perf_counter()
    for k, (setname, name, files) in enumerate(plan):
        info, joins = run_series(setname, name, files, meta, ref)
        by_stem = {i["stem"]: i for i in info}
        for j in joins:
            i = by_stem[j["slide"]]
            ts, fs = truth_of(i["img16"], j["stray_boxes"], i["um"], i["truth"], i["ign"])
            tt, ft = truth_of(i["img16"], j["target_boxes"], i["um"], i["truth"], i["ign"])
            j.update(stray_truth=ts, stray_truth_share=round(fs, 3), target_truth=tt, target_truth_share=round(ft, 3),
                     verdict="unsure" if ts < 0 or tt < 0 else ("right" if ts == tt else "wrong"))
            all_joins.append(j)
        for i in info:
            check.append(dict(set=setname, slide=i["stem"], pieces_found=i["n_found"], sections=len(i["before"]),
                              section_areas_mm2=json.dumps(i["areas"]),
                              same_as_item11=i["same"]))
            for method, secs in (("fathomscan_model", i["before"]), ("fathomscan_model_stray_joins", i["after"])):
                pm, _ = RT.targets(i["img16"].astype(np.float32), secs, i["um"])
                pm = to_truth_grid(pm, i["um"], i["truth"].shape).astype(np.int64)
                pm[i["ign"]] = -1
                s, outcome = score_detail(pm, i["truth"])
                rows.append({"set": setname, "series": name, "slide": i["stem"], "method": method, **s})
                per += [{"set": setname, "slide": i["stem"], "section": t, "method": method, "outcome": o}
                        for t, o in outcome.items()]
        print(k + 1, len(plan), setname, name, "joins", len(joins),
              [(j["slide"], j["stray_slide_number"], j["target_slide_number"], j.get("verdict")) for j in joins],
              f"{time.perf_counter() - t0:.0f}s", flush=True)
    import pandas as pd
    pd.DataFrame(rows).to_csv(out / "grouping_per_slide.csv", index=False)
    pd.DataFrame(per).to_csv(out / "grouping_per_section.csv", index=False)
    pd.DataFrame(check).to_csv(out / "pieces_check.csv", index=False)
    cols = ["set", "series", "slide", "round", "stray_slide_number", "stray_number", "stray_area_mm2",
            "target_slide_number", "target_number", "target_area_mm2", "slide_median_area_mm2", "union_share", "stray_truth", "stray_truth_share",
            "target_truth", "target_truth_share", "verdict", "stray_boxes", "target_boxes"]
    pd.DataFrame(all_joins, columns=cols).to_csv(out / "joins.csv", index=False)
    tot = pd.DataFrame(rows).groupby(["set", "method"])[["true", "found", "exact", "false_joins", "missed_joins",
                                                         "missed"]].sum().reset_index()
    tot["exact_frac"] = (tot.exact / tot.true).round(4)
    tot.to_csv(out / "grouping_scores.csv", index=False)
    print(tot.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
