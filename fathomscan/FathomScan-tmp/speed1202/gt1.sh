#!/bin/sh
# replay fast_3b's after-scan (ENDSCAN) on code $CODE; label $1
cd /c/FathomScan-tmp/round14
PY="/c/Users/USER/miniconda3/envs/fathomscan-depth/python.exe"
SRC=C:/FathomScan-tmp/gt_dec02_runs/gt_1/scans/scan_20261202_202019
R=C:/FathomScan-tmp/replay_gt1${TAG:-}
"$PY" make_replay_copy.py "$SRC" "$R" "2000-01-01 00:00:00" > /dev/null || exit 1
export QT_QPA_PLATFORM=offscreen REPLAY_CODE="${CODE:-C:/FathomScan-tmp/speed-1202}"
SLIDES=$(for d in "$R"/*/; do [ -f "$d/stitched_ch385.tif" ] && echo "${d%/}"; done | head -n -1)
( cd "$REPLAY_CODE" && timeout 900 "$PY" -m fathomscan.atlasprep --channel 385 $SLIDES 2>&1 ) | grep '"prepared"' | cut -c1-200
REPLAY_ENDSCAN=1 REPLAY_WARM=1 REPLAY_KEEP_FACES=1 timeout 900 "$PY" -u replay.py "$R" "$1" 2>&1 | grep -v "^20[0-9][0-9]-" | grep -v "^  popup" | tail -20
