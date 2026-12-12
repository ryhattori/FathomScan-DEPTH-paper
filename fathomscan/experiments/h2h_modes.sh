#!/bin/sh
# FathomScan's focus modes on the whole slide, 3 Oct 2026 (after the head-to-head): what the trust
# tier costs in accuracy for the time it saves. Interleaved N F T N F T:
#   N  notrust=1   trust never earned - a verify sweep (lazy, around the prediction) at every field
#   F  adaptive=0  no tiers - a full sweep at every field
#   T  defaults    trust earned after agreeing verifies, audit after every trusted field
# Same code (repo 6dafa9d), area and settings as fs_1..fs_5; focus put on the tissue (24265 um) first.
# Each run's raw tiles are deleted when it finishes (records, logs and the first run of each mode's
# stitched files kept); then a third z-stack truth (truth_h2h_385_c) of the same 168 fields.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
H="D:/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03"
export FATHOMSCAN_RUNS="D:\\FathomScan-data\\from_C_ZaberScope\\headtohead_2026-10-03\\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments" || exit 1
for spec in "md_N1 notrust=1" "md_F1 adaptive=0" "md_T1" "md_N2 notrust=1" "md_F2 adaptive=0" "md_T2"; do
    set -- $spec
    tag=$1; shift
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $* $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "C:/Users/USER/FathomScan" "$tag" tiles=0 stitch=1 \
        area_um=3800,25100,29300,75000 "$@" > "logs/h2h_$tag.out" 2>&1
    grep -E "scan finished:|total .* from Start|adaptive focus:|Traceback" "logs/h2h_$tag.out" | sed 's/^.*fathomscan[.a-z_]*: //' | cut -c1-170
    d=$(ls -d "$H"/fathomscan_runs/$tag/scans/scan_*/area1 2>/dev/null | head -1)
    if [ -n "$d" ]; then
        find "$d" -maxdepth 1 -regextype posix-extended -regex '.*/r[0-9]{3}_c[0-9]{3}_ch[0-9]+\.tif' -delete
        case $tag in *2) rm -f "$d"/stitched_ch*.tif ;; esac
    fi
    df -h /c | tail -1
done
S=$(date +%Y-%m-%dT%H:%M:%S)
PYTHONIOENCODING=utf-8 timeout 3000 "$PY" zstack_truth.py "$H/truth_h2h_385_c.json" "$H/positions_ws.json" half=40 step=2 > "$H/truth_h2h_385_c.log" 2>&1
E=$(date +%Y-%m-%dT%H:%M:%S)
echo "{\"start\": \"$S\", \"end\": \"$E\"}" > "$H/truth_h2h_385_c.times.json"
tail -1 "$H/truth_h2h_385_c.log"
echo "done $(date +%T)"
