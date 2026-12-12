#!/bin/sh
# fig1d_points.sh, last part (fig1d_points3.sh), 4 Oct 2026: C: filled during spd_size84_a (code_new keeps raw tiles even
# with tiles=0; fig1d_points.sh had left out final_batch.sh's tile cleanup). Same regions and
# protocol; each run's raw tiles and stitched files deleted when it finishes (records, layouts and
# logs kept). This part: 133 and 144 fields, after 21 GB of tile sets moved to Z:.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
R="D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments" || exit 1
for spec in "133a 4504.7,27040.6,27666.1,72878.5" "144a 3800.0,28244.0,29300.0,71675.1" "133b 4504.7,27040.6,27666.1,72878.5" "144b 3800.0,28244.0,29300.0,71675.1"; do
    nr=${spec%% *}; area=${spec#* }; n=${nr%?}; rep=${nr#$n}
    tag=spd_size${n}_$rep
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $(date +%T) free $(df -h /c | tail -1 | awk '{print $4}')"
    timeout 1800 "$PY" run_gui_scan.py "$SCR/code_new" "$tag" tiles=0 stitch=1 area_um=$area > "logs/$tag.out" 2>&1
    grep -E "hardware did not|Scan failed|total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
    d=$(ls -d "$R/fathomscan_runs/$tag/scans/scan_"*/area1 2>/dev/null | head -1)
    if [ -n "$d" ]; then
        find "$d" -maxdepth 1 -name 'r[0-9]*_c[0-9]*_ch[0-9]*.tif' -delete
        find "$d" -maxdepth 1 -name 'stitched_ch*.tif' -delete
    fi
done
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "done $(date +%T)"
