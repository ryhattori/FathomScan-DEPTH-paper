#!/bin/sh
# 1 Dec 2026: B2 (slot 2) and B3 (slot 3) at 10x over the VS120 rectangles (Oct positions + 0.5 mm on 3 sides, top at
# the reach line), 3/10/20 ms full LED, focus frames 3 ms, laser off, no atlas. Guard: focus <= 24480, Y <= 66570.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="${CODE:-C:/Users/USER/FathomScan}"
export FATHOMSCAN_RUNS='C:\FathomScan-tmp\obj10x_dec_runs'
export QT_QPA_PLATFORM=windows PYTHONFAULTHANDLER=1 GUARD_Z_MAX=24480 GUARD_Z_MIN=23500
cd /c/FathomScan-tmp/obj10x_dec || exit 1
tag=${1:-b2b3_1}; shift
echo "=== $tag start $(date +%T)"
timeout 3600 "$PY" run10x_scan.py "$CODE" "$tag" stitch=1 tiles=0 nohint=1 exp=3000,10000,20000 inten=1.0,1.0,1.0 \
    ffexp=3000 atlasafter=0 every=0 z0=24132 savewait=0 frames=0 \
    areas_um="38303,24062,59548,65852;68809,26039,91560,65852" "$@" > "logs/$tag.out" 2>&1
echo "$tag exit $? $(date +%T)"
grep -E "guard\]|10x lens|focus window|areas now|scan started|scan finished|Traceback|Error|refused" "logs/$tag.out" | cut -c1-220 | head -30
