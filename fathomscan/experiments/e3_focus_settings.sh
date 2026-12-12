#!/bin/sh
# E3 (PLAN_v2.md): the focus operating point, on the instrument. Release a60b176, the
# corrected calibration, the benchmark region (108 fields), four arms interleaved
# A B C D x 3 so drift and bleaching hit every arm alike:
#   A  default            trust tolerance 4 um, audit after 4 trusted fields (doubling to 16)
#   B  audit=1            audit after 1 trusted field (doubling to 4)
#   C  notrust=1          a verify sweep at every field
#   D  adaptive=0         a full sweep at every field (the conventional approach)
# then a z-stack ground truth around the median of all twelve runs (+/-40 um, 2 um,
# 385 nm at 5 ms) and a 12-field re-stack for drift.
#   sh e3_focus_settings.sh <code root>
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="$1"
export FATHOMSCAN_RUNS="D:\\FathomScan-data\\from_C_ZaberScope\\replicate_2026-09-30\\fathomscan_runs"
HERE="/c/Users/USER/FathomScan-paper"
OUT="$HERE/benchmark/replicate"
cd "$HERE/experiments"
mkdir -p logs
for i in 1 2 3; do
    for arm in A B C D; do
        case $arm in
            A) opts="" ;;
            B) opts="audit=1" ;;
            C) opts="notrust=1" ;;
            D) opts="adaptive=0" ;;
        esac
        tag="e3_${arm}${i}"
        echo "=== $tag $(date +%T) $opts"
        timeout 1800 "$PY" run_gui_scan.py "$CODE" "$tag" $opts > "logs/$tag.out" 2>&1
        grep -E "hardware did not|did not start|focus model|Scan complete|total .* from Start|adaptive focus:|seconds per field|Traceback|Error" "logs/$tag.out" | cut -c1-230
    done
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
