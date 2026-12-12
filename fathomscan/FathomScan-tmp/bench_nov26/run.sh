#!/bin/sh
# 26 Nov 2026: the 25 Nov brain (benchmark candidate) rescanned on main 9cccd00 - one click, 5/100/200 ms, laser off.
# Auto focus first on slide 1's largest section (xy0; the one click's own AF-first, laser allowed for it), then scan laser off.
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
CODE="${CODE:-C:/Users/USER/FathomScan}"
export FATHOMSCAN_RUNS='C:\FathomScan-tmp\bench_nov26_runs'
export QT_QPA_PLATFORM=windows
export PYTHONFAULTHANDLER=1
cd /c/FathomScan-tmp/bench_nov26 || exit 1
tag=${1:-nov26_1}; shift
HOLDER="3800,19000,29300,75250;35675,19000,61175,75250;67550,19000,93050,75250;99425,19000,124925,75250"
echo "=== $tag start $(date +%T)"
timeout 3600 "$PY" run4x_scan.py "$CODE" "$tag" stitch=1 tiles=0 nohint=1 exp=5000,100000,200000 inten=1.0,1.0,1.0 \
    ffexp=3000 oneclick=1 atlas=1 every=0 z0=24380 xy0=27510,63312 aflaser=1 savewait=0 frames=0 find="$HOLDER" "$@" > "logs/$tag.out" 2>&1
echo "$tag exit $? $(date +%T)"
grep -E "one click|find the tissue:|scan finished|stitch idle|atlas:|Traceback|Error" "logs/$tag.out" | cut -c1-240
