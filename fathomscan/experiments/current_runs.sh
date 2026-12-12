#!/bin/sh
# 2 October 2026 evening, the released code (85838e1) at its defaults, same brain-section slide:
# the whole slide twice (the docs/manuscript showcase and E5's full-slide throughput), then the
# time-versus-area series (1, 4, 12, 40, 108 fields, two runs each; regions as scaling_runs.sh).
# Focus is put on the tissue (24265 um) before every run, as a user leaves it after framing.
#   sh current_runs.sh <code root>
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="$1"
SCR="C:/Users/USER/AppData/Local/Temp/claude/C--Users-Hattori-Lab-Downloads/2240dd4a-f80f-4dc7-8614-20c0f9c53009/scratchpad"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\current_2026-10-02\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
mkdir -p logs
run() {
    tag=$1; shift
    "$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
    echo "=== $tag $(date +%T) $*"
    timeout 1800 "$PY" run_gui_scan.py "$CODE" "$tag" "$@" > "logs/$tag.out" 2>&1
    grep -E "hardware did not|did not start|scan finished:|total .* from Start|adaptive focus:|Traceback|Error" "logs/$tag.out" | sed 's/^.*fathomscan[.a-z]*: //' | cut -c1-200
}
run ws_cur1 tiles=1 stitch=1 area_um=3800,25100,29300,75000
run ws_cur2 tiles=1 stitch=1 area_um=3800,25100,29300,75000
for rep in a b; do
    run cur_size1_$rep   area_um=14527.8,48818.7,17643.0,51100.4
    run cur_size4_$rep   area_um=12735.6,47512.8,19435.2,52406.3
    run cur_size12_$rep  area_um=11091.4,45104.4,21079.3,54814.8
    run cur_size40_$rep  area_um=7803.2,40287.6,24367.6,59631.6
    run cur_size108_$rep area_um=6695.1,28907.1,25475.7,71012.0
done
"$PY" "$SCR/focus_to.py" 24265 2>&1 | tail -1
echo "done $(date +%T)"
