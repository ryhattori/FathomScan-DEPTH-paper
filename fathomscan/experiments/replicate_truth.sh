#!/bin/sh
# Replicate benchmark, 30 Sep 2026 evening: after rep1-rep3 (run_gui_scan.py at
# release 61b3fb2 defaults), build the reference positions, stack every field
# (+/-40 um, 2 um, 385 nm at 5 ms - the morning's protocol but wider), then
# stack 12 of them again to measure specimen drift across the reference.
set -e
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
HERE="/c/Users/USER/FathomScan-paper"
OUT="$HERE/benchmark/replicate"
RUNS="D:\\FathomScan-data\\from_C_ZaberScope\\replicate_2026-09-30\\fathomscan_runs"
mkdir -p "$OUT"
cd "$HERE/experiments"
"$PY" replicate_positions.py "$RUNS" "$OUT/positions_rep.json" rep1 rep2 rep3
echo "reference start $(date +%T)"
"$PY" zstack_truth.py "$OUT/truth_rep_385.json" "$OUT/positions_rep.json" half=40 step=2 channel=385 exp_us=5000 > "$OUT/truth_rep_385.log" 2>&1
tail -1 "$OUT/truth_rep_385.log"
echo "drift start $(date +%T)"
"$PY" zstack_truth.py "$OUT/truth_rep_drift_385.json" "$OUT/positions_rep_drift.json" half=40 step=2 channel=385 exp_us=5000 > "$OUT/truth_rep_drift_385.log" 2>&1
tail -1 "$OUT/truth_rep_drift_385.log"
echo "done $(date +%T)"
