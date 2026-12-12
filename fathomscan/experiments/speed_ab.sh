#!/bin/sh
# Whole-slide speed changes (image seed at the grid's middle, no laser relight after a field
# with nothing to focus on, 3-s cap on mid-scan locks) against the release, 2-3 Oct 2026:
# 15 whole-slide scans, released code (85838e1) O and the new code N interleaved
# O N N O N N O N N O N N O N N, focus put on the tissue (24265 um) before each; then a
# z-stack ground truth of the whole-slide grid (zstack_truth.py, +/-40 um in 2 um); then the
# 1-108-field series on the new code.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
R="D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
mkdir -p logs "$R"
i=0
for arm in O N N O N N O N N O N N O N N; do
    i=$((i + 1))
    case $arm in O) code=code_head; tag=$(printf "spd_old_%02d" $i) ;; N) code=code_new; tag=$(printf "spd_new_%02d" $i) ;; esac
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "$SCR/$code" "$tag" tiles=0 stitch=1 area_um=3800,25100,29300,75000 > "logs/$tag.out" 2>&1
    grep -E "hardware did not|scan finished:|total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
done
"$PY" - <<'PY'
import json, glob, numpy as np
R = r"D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02"
zs = {}
for f in glob.glob(R + "/fathomscan_runs/spd_new_*/scans/scan_*/area1/acquisition.json"):
    for r in json.load(open(f))["records"]:
        if r["channel"] == "385":
            zs.setdefault((r["row"], r["col"]), []).append((r["actual_x_um"], r["actual_y_um"], r["actual_z_um"]))
pos = [{"row": k[0], "col": k[1], "x": float(np.mean([v[0] for v in vs])), "y": float(np.mean([v[1] for v in vs])),
        "z0": round(float(np.median([v[2] for v in vs])), 1)} for k, vs in sorted(zs.items())]
json.dump(pos, open(R + "/positions_speed.json", "w"), indent=1)
print(len(pos), "truth positions")
PY
echo "=== truth $(date +%T)"
PYTHONIOENCODING=utf-8 timeout 3000 "$PY" zstack_truth.py "$R/truth_speed_385.json" "$R/positions_speed.json" half=40 step=2 > "$R/truth_speed_385.log" 2>&1
tail -1 "$R/truth_speed_385.log"
# then the time-versus-area series on the new code (regions as scaling_runs.sh), two runs each
for rep in a b; do
    for spec in "1 14527.8,48818.7,17643.0,51100.4" "4 12735.6,47512.8,19435.2,52406.3"                 "12 11091.4,45104.4,21079.3,54814.8" "40 7803.2,40287.6,24367.6,59631.6"                 "108 6695.1,28907.1,25475.7,71012.0"; do
        n=${spec%% *}; area=${spec#* }
        tag=spd_size${n}_$rep
        "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
        echo "=== $tag $(date +%T)"
        timeout 1800 "$PY" run_gui_scan.py "$SCR/code_new" "$tag" tiles=0 stitch=1 area_um=$area > "logs/$tag.out" 2>&1
        grep -E "hardware did not|total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
    done
done
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "done $(date +%T)"
