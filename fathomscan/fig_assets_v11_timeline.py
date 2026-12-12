"""Draft 11 (1 Dec 2026): Fig. 1b's and Fig. 6a's timeline from a released-code one-click run - the median-time of the
three repeat runs of the 80-section brain (fast_3b, 30 Nov 2026, main 7b84819, 4/10/20 ms), replacing run E (16 Oct
2026 code). Seconds from the click: the log's times less its 'find the tissue' line, plus the click-to-log lead the
harness measured (its "3D built" from the button, 467.5 s, against the log's rebuild line).
    python fig_assets_v11_timeline.py   -> figures/v9/assets/timeline_fast3b.json"""
import json, re
from datetime import datetime
from pathlib import Path

RUN = Path(r"E:\Ryoma\FathomScan-data\bench_nov26_runs\fast_3b")
SCAN = RUN / "scans" / "scan_20261130_213843"
OUT = Path(__file__).resolve().parent / "figures" / "v9" / "assets"
BUILT_FROM_CLICK = 467.5                                     # harness log logs/fast_3b.out: "3D built 467.5 s"
log = (RUN / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace").splitlines()
t = lambda line: datetime.strptime(line[:23], "%Y-%m-%d %H:%M:%S,%f")      # noqa: E731
start = [i for i, x in enumerate(log) if "find the tissue in the slide holder" in x][-1]
log = log[start:]
t0 = t(log[0])
ev = {"survey_end": None, "written": [], "prepared": [], "scan_end": None, "open": None, "placed": None, "built": None}
for x in log:
    s = lambda: (t(x) - t0).total_seconds()                  # noqa: E731
    if "find the tissue: areas set" in x: ev["survey_end"] = s()
    elif "Stitched images written" in x: ev["written"].append(s())
    elif '{"prepared"' in x: ev["prepared"].append(s())
    elif "scan finished:" in x: ev["scan_end"] = s()
    elif "slide(s) opened in" in x: ev["open"] = s()
    elif re.search(r"sections placed with DEPTH in", x): ev["placed"] = s()
    elif "rebuilt in 3D" in x: ev["built"] = s()
lead = BUILT_FROM_CLICK - ev["built"]
for k, v in list(ev.items()):
    ev[k] = [round(a + lead, 3) for a in v] if isinstance(v, list) else round(v + lead, 3)
spans = []
for s_ in range(1, 5):
    ts = [datetime.fromisoformat(json.loads(q)["timestamp"]) for q in open(SCAN / f"slot{s_}" / "records.jsonl")]
    spans.append([round((min(ts) - t0).total_seconds() + lead, 3), round((max(ts) - t0).total_seconds() + lead, 3)])
ev["slide_scan"] = spans
ev["fields"] = 616
ev["sections"] = 80
ev["lead_s"] = round(lead, 2)
json.dump(ev, open(OUT / "timeline_fast3b.json", "w"), indent=1)
print(json.dumps(ev))
