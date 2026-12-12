#!/usr/bin/env bash
# Micro-Manager, laser on vs laser off during exposures, back to back, each run
# prepared the same way: reference the HL04 on reflection A at the central field
# (set_laser_surface_reference.py), take the offset it measures, scan the 114
# fields, then check the central field's lock again to see how far it drifted.
#
#     bash mm_pair.sh
set -u
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
MMPY="/c/Users/USER/Downloads/benchmark-tools/mmenv/Scripts/python.exe"
HERE="$(cd "$(dirname "$0")" && pwd)"
H4="$HERE/../benchmark/hl04"
BENCH="/d/FathomScan-data/from_C_ZaberScope/benchmark_2026-09-30"
POS="$(cygpath -m "$BENCH/micromanager_laseroff/positions.json")"

run() {  # run <tag> <laser_off 0|1>
    local tag=$1 off=$2
    local out="$BENCH/micromanager_pair_$tag"
    mkdir -p "$out"
    echo "=== $tag: reference $(date +%H:%M:%S)"
    "$PY" "$HERE/set_laser_surface_reference.py" "$H4/surface_reference_pair_$tag.json" \
        z_ref=23862 band_lo=23764.5 band_hi=24010 | grep -E "focus zero|lock "
    local offset
    offset=$("$PY" -c "import json;print(round(json.load(open(r'$(cygpath -m "$H4/surface_reference_pair_$tag.json")'))['offset_um'],1))")
    echo "=== $tag: offset $offset um; scan $(date +%H:%M:%S)"
    local helper=""
    if [ "$off" = "1" ]; then
        "$PY" -u "$HERE/laser_switch_server.py" port=50817 > "$out/laser_switch.log" 2>&1 &
        helper=$!
        sleep 3
    fi
    "$MMPY" -u "$HERE/mm_scan_offset.py" "$POS" "$(cygpath -m "$out")" start_um=23780 offset_um="$offset" \
        laser_off="$off" > "$out/run.log" 2>&1
    grep -E "AF band|Micro-Manager scan:" "$out/run.log"
    if [ -n "$helper" ]; then
        "$MMPY" -c "import socket;s=socket.create_connection(('127.0.0.1',50817));f=s.makefile('rw',newline='\n');f.write('quit\n');f.flush();print('helper',f.readline().strip())"
        wait "$helper"
    fi
    echo "=== $tag: lock check after the scan $(date +%H:%M:%S)"
    "$PY" "$HERE/laser_offset_check.py" "$H4/pair_check_after_$tag.json" 23780 "$offset" 9,2 9,2 | grep -E "^r"
}

run on 0
run off 1
echo "=== done $(date +%H:%M:%S)"
