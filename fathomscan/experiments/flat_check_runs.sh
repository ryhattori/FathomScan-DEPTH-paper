#!/bin/sh
# The new 4x lamp references against the old, on the tissue slide (2 October 2026):
# the same 108-field region, the same code (working copy), laser off, focus put at
# 24247 um before each scan; old references (Documents/FathomScan) then the new ones
# (fathomscan_runs/flatref_new/data, from analysis/uniform_flat.py + uniform_shift_fit.py).
#   sh flat_check_runs.sh <code root>
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="$1"
SCRATCH="C:\Users\USER\AppData\Local\Temp\claude\C--Users-Hattori-Lab-Downloads\2240dd4a-f80f-4dc7-8614-20c0f9c53009\scratchpad"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
mkdir -p logs
for run in old1 new1; do
    case $run in
        old*) opts="laser=off" ;;
        new*) opts="laser=off data=flatref_new" ;;
    esac
    tag="flat_${run}"
    "$PY" "$SCRATCH\focus_to.py" 24247 2>&1 | tail -1
    echo "=== $tag $(date +%T) $opts"
    timeout 1800 "$PY" run_gui_scan.py "$CODE" "$tag" $opts > "logs/$tag.out" 2>&1
    grep -E "hardware did not|did not start|focus model|Scan complete|total .* from Start|adaptive focus:|flat refined|flat not refined|Traceback|Error" "logs/$tag.out" | cut -c1-230
done
echo "done $(date +%T)"
