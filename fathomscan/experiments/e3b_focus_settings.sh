#!/bin/sh
# E3, resumed (PLAN_v2.md). Cycle 1 of A, B, C ran at 20:09-20:14 and never used the laser;
# the first D run and the second cycle locked on an HL04 reference that no longer sits on the
# tissue (every field ~565 um below it) and were set aside (fathomscan_runs/invalid_laser_misref_*).
# Here: the laser is off for every arm (D is then a pure image sweep at every field), and focus
# is put at 24247 um - where A1 started and found the tissue - before every scan.
#   sh e3b_focus_settings.sh <code root>
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="$1"
SCRATCH="C:\Users\USER\AppData\Local\Temp\claude\C--Users-Hattori-Lab-Downloads\2240dd4a-f80f-4dc7-8614-20c0f9c53009\scratchpad"
export FATHOMSCAN_RUNS="D:\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs"
HERE="/c/Users/USER/FathomScan-paper"
OUT="$HERE/benchmark/replicate"
cd "$HERE/experiments"
mkdir -p logs
for run in D1 A2 B2 C2 D2 A3 B3 C3 D3; do
    arm=$(echo "$run" | cut -c1)
    case $arm in
        A) opts="laser=off" ;;
        B) opts="laser=off audit=1" ;;
        C) opts="laser=off notrust=1" ;;
        D) opts="laser=off adaptive=0" ;;
    esac
    tag="e3_${run}"
    "$PY" "$SCRATCH\focus_to.py" 24247 2>&1 | tail -1
    echo "=== $tag $(date +%T) $opts"
    timeout 1800 "$PY" run_gui_scan.py "$CODE" "$tag" $opts > "logs/$tag.out" 2>&1
    grep -E "hardware did not|did not start|focus model|Scan complete|total .* from Start|adaptive focus:|Traceback|Error" "logs/$tag.out" | cut -c1-230
done
TAGS=""
for i in 1 2 3; do for arm in A B C D; do TAGS="$TAGS e3_${arm}${i}"; done; done
"$PY" replicate_positions.py "$FATHOMSCAN_RUNS" "$OUT/positions_e3.json" $TAGS
echo "reference start $(date +%T)"
FATHOMSCAN_CODE="$CODE" "$PY" zstack_truth.py "$OUT/truth_e3_385.json" "$OUT/positions_e3.json" half=40 step=2 channel=385 exp_us=5000 > "$OUT/truth_e3_385.log" 2>&1
tail -1 "$OUT/truth_e3_385.log"
FATHOMSCAN_CODE="$CODE" "$PY" zstack_truth.py "$OUT/truth_e3_drift_385.json" "$OUT/positions_e3_drift.json" half=40 step=2 channel=385 exp_us=5000 > "$OUT/truth_e3_drift_385.log" 2>&1
tail -1 "$OUT/truth_e3_drift_385.log"
echo "done $(date +%T)"
