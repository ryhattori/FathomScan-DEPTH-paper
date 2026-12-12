#!/bin/sh
# Seam registration on the microscope, 3 Oct 2026: one whole-slide FathomScan run with the
# registration code (seamwarp.measure_rigid / solve_positions, streamed through stream.BandGate),
# same area and settings as fs_1..5 and md_*, tiles KEPT so the seam-straddling reference frames
# (seam_ref/) can be re-registered against this run's own tiles; then the seams of the delivered
# stitched file scored against them.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
H="D:/FathomScan-data/from_C_ZaberScope/headtohead_2026-10-03"
TAG=${1:-reg_1}
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments" || exit 1
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "=== $TAG $(date +%T)"
timeout 1800 "$PY" run_gui_scan.py "C:/Users/USER/FathomScan" "$TAG" tiles=1 stitch=1 \
    area_um=3800,25100,29300,75000 > "logs/h2h_$TAG.out" 2>&1
grep -E "scan finished:|total .* from Start|seam scout:|seam registration|stitched 568|stale|Traceback|Error" "logs/h2h_$TAG.out" \
    | sed 's/^.*fathomscan[.a-z_]*: //' | cut -c1-220
d=$(ls -d "$H"/fathomscan_runs/$TAG/scans/scan_*/area1 2>/dev/null | head -1)
echo "run folder: $d"
df -h /c | tail -1
cd "/c/Users/USER/FathomScan-paper/analysis" || exit 1
timeout 3600 "$PY" seam_truth.py "$H/seam_ref" scan="$d" out=seam_truth_$TAG.json 2>&1 | tail -12
echo "done $(date +%T)"
