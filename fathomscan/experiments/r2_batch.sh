#!/bin/sh
# Speed round 2 (3 Oct 2026): the verify decision no longer waits on specimen checks, and a
# pre-positioned field starts its sweep without moving again. Whole slides P N N N P N N N P N N N N
# (P = round 1 final, code_new; N = round 2, code_r2), focus on the tissue (24265 um) before each;
# tiles deleted after each, stitched files too except r2_new_02's; then a z-stack ground truth.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
R="D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
i=0
for arm in P N N N P N N N P N N N N; do
    i=$((i + 1))
    case $arm in P) code=code_new; tag=$(printf "r2_prev_%02d" $i) ;; N) code=code_r2; tag=$(printf "r2_new_%02d" $i) ;; esac
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "$SCR/$code" "$tag" tiles=0 stitch=1 area_um=3800,25100,29300,75000 > "logs/$tag.out" 2>&1
    grep -E "hardware did not|scan finished:|total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
    d=$(ls -d "$R/fathomscan_runs/$tag/scans/scan_"*/area1 2>/dev/null | head -1)
    if [ -n "$d" ]; then
        find "$d" -maxdepth 1 -name 'r[0-9]*_c[0-9]*_ch[0-9]*.tif' -delete
        [ "$tag" = "r2_new_02" ] || find "$d" -maxdepth 1 -name 'stitched_ch*.tif' -delete
    fi
done
echo "=== truth3 $(date +%T)"
PYTHONIOENCODING=utf-8 timeout 3000 "$PY" zstack_truth.py "$R/truth_speed3_385.json" "$R/positions_speed.json" half=40 step=2 > "$R/truth_speed3_385.log" 2>&1
tail -1 "$R/truth_speed3_385.log"
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "batch done $(date +%T)"
