#!/bin/sh
# The figure's whole-slide scans on the final code (focus/laser speed changes + per-band flush
# without the interpreter lock), 3 Oct 2026: O N N N O N N N O N N N N (O = release 85838e1,
# N = final), focus put on the tissue (24265 um) before each; each scan's tiles deleted when it
# finishes (records and logs kept), and its stitched files too except fin_new_02's; then a second
# z-stack ground truth of the same grid. Waits for speed_ab.sh to finish first.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
R="D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
# The series' own last line, "done HH:MM:SS" - not the ground truth's "done: 168 fields ..."
# (matching "^done" started this batch during the series on 3 Oct 00:23, and the two scans
# fought over the camera; spd_size1_a lost two frames and is redone here).
until grep -q "^done [0-9]" logs/speed_ab.log; do sleep 15; done
R0="$R/fathomscan_runs"
if [ -d "$R0/spd_size1_a" ] && [ ! -d "$R0/spd_size1_a_failed" ]; then
    mv "$R0/spd_size1_a" "$R0/spd_size1_a_failed"; mv logs/spd_size1_a.out logs/spd_size1_a_failed.out
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== spd_size1_a (redo) $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "$SCR/code_new" spd_size1_a tiles=0 stitch=1 area_um=14527.8,48818.7,17643.0,51100.4 > logs/spd_size1_a.out 2>&1
    grep -E "hardware did not|total .* from Start|failure|Traceback" logs/spd_size1_a.out | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
fi
i=0
for arm in O N N N O N N N O N N N N; do
    i=$((i + 1))
    case $arm in O) code=code_head; tag=$(printf "fin_old_%02d" $i) ;; N) code=code_new; tag=$(printf "fin_new_%02d" $i) ;; esac
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "$SCR/$code" "$tag" tiles=0 stitch=1 area_um=3800,25100,29300,75000 > "logs/$tag.out" 2>&1
    grep -E "hardware did not|scan finished:|total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
    d=$(ls -d "$R/fathomscan_runs/$tag/scans/scan_"*/area1 2>/dev/null | head -1)
    if [ -n "$d" ]; then
        find "$d" -maxdepth 1 -name 'r[0-9]*_c[0-9]*_ch[0-9]*.tif' -delete
        [ "$tag" = "fin_new_02" ] || find "$d" -maxdepth 1 -name 'stitched_ch*.tif' -delete
    fi
done
echo "=== truth2 $(date +%T)"
PYTHONIOENCODING=utf-8 timeout 3000 "$PY" zstack_truth.py "$R/truth_speed2_385.json" "$R/positions_speed.json" half=40 step=2 > "$R/truth_speed2_385.log" 2>&1
tail -1 "$R/truth_speed2_385.log"
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "done $(date +%T)"
