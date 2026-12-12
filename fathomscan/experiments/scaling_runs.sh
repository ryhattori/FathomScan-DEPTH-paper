#!/bin/sh
# Throughput scaling, 30 Sep 2026 evening, same slide, release 61b3fb2 defaults.
# Nested regions centred in area1 (edges in stage um; field counts checked with
# fathomscan.tiling.compute_grid at 5 % minimum overlap): 1, 4, 12, 40 fields,
# two runs each; area1 itself (108 fields) is the three replicate runs rep1-3.
# Then area1 once in Full detail (bin 1) and once in Sensitive (bin 2, full
# exposure); run_gui_scan.py mode= rescales the saved Fast exposures x4.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="$1"
export FATHOMSCAN_RUNS="D:\\FathomScan-data\\from_C_ZaberScope\\replicate_2026-09-30\\fathomscan_runs"
cd "/c/Users/USER/FathomScan-paper/experiments"
run() {
    tag=$1; shift
    echo "=== $tag $(date +%T) $*"
    timeout 1800 "$PY" run_gui_scan.py "$CODE" "$tag" "$@" > "$tag.out" 2>&1
    grep -E "hardware did not|did not start|Scan complete|scan finished after|stitch idle|total .* from Start|adaptive focus:|Traceback|Error" "$tag.out" | cut -c1-260
    mkdir -p logs && mv "$tag.out" "logs/$tag.out"
}
for rep in a b; do
    run size1_$rep  area_um=14527.8,48818.7,17643.0,51100.4
    run size4_$rep  area_um=12735.6,47512.8,19435.2,52406.3
    run size12_$rep area_um=11091.4,45104.4,21079.3,54814.8
    run size40_$rep area_um=7803.2,40287.6,24367.6,59631.6
done
run mode_full mode=0
run mode_sensitive mode=2
echo "done $(date +%T)"
