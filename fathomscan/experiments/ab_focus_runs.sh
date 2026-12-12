#!/bin/sh
# Focus-score A/B, 30 Sep 2026 late evening, same slide, area1, defaults, the
# user's calibration of that day (unchanged): release 61b3fb2 (median of per-
# block normalised gradient energy) against the development tree (energy
# pooled over the tissue blocks, dominant-block guard). Interleaved
# rel/dev/rel/dev/rel/dev so drift and bleaching hit both arms alike; then a
# fresh reference at the same fields (+/-40 um around the per-field median of
# all six runs, 2 um, 385 nm at 5 ms) and a 12-field re-stack for drift.
#   sh ab_focus_runs.sh <release code root> <dev code root>
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
REL="$1"
DEV="$2"
export FATHOMSCAN_RUNS="D:\\FathomScan-data\\from_C_ZaberScope\\replicate_2026-09-30\\fathomscan_runs"
HERE="/c/Users/USER/FathomScan-paper"
OUT="$HERE/benchmark/replicate"
cd "$HERE/experiments"
mkdir -p logs
for i in 1 2 3; do
    for arm in rel dev; do
        tag="ab_${arm}${i}"
        code=$REL; [ "$arm" = dev ] && code=$DEV
        echo "=== $tag $(date +%T)"
        timeout 1800 "$PY" run_gui_scan.py "$code" "$tag" > "logs/$tag.out" 2>&1
        grep -E "hardware did not|did not start|Scan complete|scan finished after|total .* from Start|adaptive focus:|Traceback|Error" "logs/$tag.out" | cut -c1-240
    done
done
"$PY" replicate_positions.py "$FATHOMSCAN_RUNS" "$OUT/positions_ab.json" ab_rel1 ab_dev1 ab_rel2 ab_dev2 ab_rel3 ab_dev3
echo "reference start $(date +%T)"
FATHOMSCAN_CODE="$REL" "$PY" zstack_truth.py "$OUT/truth_ab_385.json" "$OUT/positions_ab.json" half=40 step=2 channel=385 exp_us=5000 > "$OUT/truth_ab_385.log" 2>&1
tail -1 "$OUT/truth_ab_385.log"
FATHOMSCAN_CODE="$REL" "$PY" zstack_truth.py "$OUT/truth_ab_drift_385.json" "$OUT/positions_ab_drift.json" half=40 step=2 channel=385 exp_us=5000 > "$OUT/truth_ab_drift_385.log" 2>&1
tail -1 "$OUT/truth_ab_drift_385.log"
echo "done $(date +%T)"
