"""Focus accuracy from the interleaved verify-sweep experiments (2026-09-29).

At fixed fields, the production verify sweep (Acquisition._fine_focus, lazy)
was started from deliberately offset heights, arms interleaved; one full
(escalation) sweep per arm per field is the referee. Error = where the short
sweep left focus minus the referee's peak for that field.
"""
import json, statistics as st, sys
from pathlib import Path
S = Path(__file__).resolve().parent / "data"      # copies of the 29 Sep experiment files
out = {}
for t in "abcdefg":
    p = S / f"focus_exp_{t}.json"
    if not p.exists():
        continue
    d = json.loads(p.read_text())
    arms = sorted({str(r["exp_us"]) for r in d})
    kinds = sorted({r["kind"] for r in d})
    full = {}
    for r in d:
        if r["kind"] != "lazy":
            full.setdefault(tuple(r["field"]), []).append(r["best"])
    ref = {f: st.median(v) for f, v in full.items()}
    res = {}
    for arm in arms:
        rows = [r for r in d if str(r["exp_us"]) == arm and r["kind"] == "lazy" and tuple(r["field"]) in ref]
        err = [r["best"] - ref[tuple(r["field"])] for r in rows]
        off = [r["start"] - ref[tuple(r["field"])] for r in rows]
        moved = [r for r in rows if r["moved"]]
        res[arm] = dict(n=len(rows), fields=len({tuple(r["field"]) for r in rows}),
                        med_abs_err=round(st.median(abs(e) for e in err), 2) if err else None,
                        p90_abs_err=round(sorted(abs(e) for e in err)[int(0.9 * (len(err) - 1))], 2) if err else None,
                        med_abs_start=round(st.median(abs(o) for o in off), 2) if off else None,
                        declined=round(1 - len(moved) / len(rows), 3) if rows else None,
                        med_frames=st.median(r["frames"] for r in rows) if rows else None,
                        med_seconds=round(st.median(r["seconds"] for r in rows), 3) if rows else None,
                        pairs=[(round(o, 2), round(e, 2), bool(r["moved"])) for o, e, r in zip(off, err, rows)])
    out[t] = dict(arms=arms, kinds=kinds, n_fields=len(ref), results=res)
    print(f"== {t}: kinds {kinds}, referee fields {len(ref)}")
    for arm, r in res.items():
        print(f"   {arm:>8}: n {r['n']:3d} fields {r['fields']:2d}  |err| med {r['med_abs_err']} p90 {r['p90_abs_err']}  "
              f"|start| med {r['med_abs_start']}  declined {r['declined']}  frames {r['med_frames']}  {r['med_seconds']} s")
Path("focus_accuracy.json").write_text(json.dumps(out, indent=1))
