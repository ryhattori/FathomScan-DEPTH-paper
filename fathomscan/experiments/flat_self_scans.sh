#!/bin/sh
# FathomScan's residual flat-field error measured in focus on the tissue (3 Oct 2026): the whole slide at the
# default grid (A) and at 25% overlap (B: steps 0.55 mm shorter in X, 0.47 mm in Y, so a point of the tissue
# falls at every position within a field over the slide); A over B folded on A's grid = the residual's shape.
# usage: flat_self_scans.sh <tag suffix> [code root]
SUF=${1:-1}
CODE=${2:-"C:/Users/USER/FathomScan"}
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
H="D:/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments" || exit 1
for spec in "flatA_$SUF" "flatB_$SUF overlap=25"; do
    set -- $spec
    tag=$1; shift
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $* $(date +%T)"
    timeout 1800 "$PY" run_gui_scan.py "$CODE" "$tag" tiles=0 stitch=1 area_um=3800,25100,29300,75000 "$@" > "logs/h2h_$tag.out" 2>&1
    grep -E "Start scan|scan finished:|total .* from Start|Traceback" "logs/h2h_$tag.out" | sed 's/^.*fathomscan[.a-z_]*: //' | cut -c1-170
    d=$(ls -d "$H"/fathomscan_runs/$tag/scans/scan_*/area1 2>/dev/null | head -1)
    [ -n "$d" ] && find "$d" -maxdepth 1 -regextype posix-extended -regex '.*/r[0-9]{3}_c[0-9]{3}_ch[0-9]+\.tif' -delete
    df -h /c | tail -1
done
echo "done $(date +%T)"
