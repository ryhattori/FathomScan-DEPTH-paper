#!/bin/sh
# fresh replay copy + atlasprep (timed), then the prepared cache's file list saved for reset.sh
PY="/c/Users/USER/miniconda3/envs/fathomscan-depth/python.exe"
SRC="${1:-C:/Users/USER/Documents/ZaberScope/scan_20261029_124218}"
R="C:/FathomScan-tmp/replay_${2:-oct29}"
CODE="${CODE:-C:/Users/USER/FathomScan}"
"$PY" make_replay_copy.py "$SRC" "$R" "2000-01-01 00:00:00" > /dev/null
export QT_QPA_PLATFORM=offscreen
SLIDES=$(for d in "$R"/*/; do [ -f "$d/stitched_ch385.tif" ] && echo "${d%/}"; done)
( cd "$CODE" && timeout 900 "$PY" -m fathomscan.atlasprep --channel 385 $SLIDES 2>&1 ) | grep '"prepared"'
( cd "$R" && find . -type f ! -name "stitched_*" ! -name "prepared.tar" | sort > prepared_list.txt && tar -cf prepared.tar -T prepared_list.txt )
