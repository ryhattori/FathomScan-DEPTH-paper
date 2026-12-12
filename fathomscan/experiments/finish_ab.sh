#!/bin/sh
# Why the stitched files now take 4-19 s after the last field (3-4 s this morning):
# the 108-field region, code before the stitch changes of 2 Oct (dbab3a9) against the
# current release (85838e1), alternated, two runs each; focus put on the tissue first.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\current_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
until grep -q "^done:" "D:/FathomScan-data/from_C_ZaberScope/current_2026-10-02/truth_ws_cur_385.log"; do sleep 10; done
for rep in a b; do
  for v in dbab3a9 head; do
    tag=fin_${v}_$rep
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "$SCR/code_$v" "$tag" area_um=6695.1,28907.1,25475.7,71012.0 > "logs/$tag.out" 2>&1
    grep -E "total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
  done
done
echo "done $(date +%T)"
