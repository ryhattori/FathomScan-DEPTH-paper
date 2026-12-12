#!/bin/sh
# More points for Fig. 1d (time against area), 4 Oct 2026: the spd_size series of speed_ab.sh
# filled in - 2, 6, 20, 28, 60, 84, 133 and 144 fields (regions centred as the series, 5 %
# minimum overlap; 144 = the slide's full width), two runs each, same code (code_new), same
# defaults, focus put on the tissue (24265 um) before each. Tiles not kept; each run's
# stitched files deleted when it finishes (records and logs kept) - C: has ~5 GB free.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
R="D:/FathomScan-data/from_C_ZaberScope/speed_2026-10-02"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments" || exit 1
for rep in a b; do
    for spec in "2 14365.4,47499.3,17805.4,52419.8" "6 12722.0,46295.9,19448.8,53623.2" \
                "20 9435.1,43888.9,22735.7,56030.2" "28 9435.1,41482.0,22735.7,58437.1" \
                "60 7791.6,35464.8,24379.2,64454.3" "84 6148.1,33057.9,26022.7,66861.2" \
                "133 4504.7,27040.6,27666.1,72878.5" "144 3800.0,28244.0,29300.0,71675.1"; do
        n=${spec%% *}; area=${spec#* }
        tag=spd_size${n}_$rep
        "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
        echo "=== $tag $(date +%T)"
        timeout 1800 "$PY" run_gui_scan.py "$SCR/code_new" "$tag" tiles=0 stitch=1 area_um=$area > "logs/$tag.out" 2>&1
        grep -E "hardware did not|total .* from Start|Traceback" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-160
        d=$(ls -d "$R/fathomscan_runs/$tag/scans/scan_"*/area1 2>/dev/null | head -1)
        [ -n "$d" ] && find "$d" -maxdepth 1 -name 'stitched_ch*.tif' -delete
    done
done
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "done $(date +%T)"
