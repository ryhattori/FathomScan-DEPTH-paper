#!/bin/sh
# reset to prepared, then replay placing -> 3D.  $1 label; env passed through
PY="/c/Users/USER/miniconda3/envs/fathomscan-depth/python.exe"
CODE="${REPLAY_CODE:-C:/Users/USER/FathomScan}"
TAR="C:/FathomScan-tmp/replay_${R:-oct29}/prepared.tar"
if [ -n "$(find "$CODE/fathomscan" -name '*.py' -newer "$TAR" 2>/dev/null | head -1)" ]; then
  echo "re-preparing (code changed)"; CODE="$CODE" sh prep_once.sh "C:/Users/USER/Documents/ZaberScope/scan_20261029_124218" ${R:-oct29} | cut -c1-160
fi
sh reset.sh ${R:-oct29}
export QT_QPA_PLATFORM=offscreen REPLAY_WARM=${REPLAY_WARM-1} REPLAY_KEEP_FACES=1
timeout 900 "$PY" -u replay.py "C:/FathomScan-tmp/replay_${R:-oct29}" "$1" 2>&1 | grep -v "^20[0-9][0-9]-" | grep -E "volume|released|popup|ENDSCAN|Error|Traceback|rror:" | "$PY" -c "
import sys, re
last = None
for ln in sys.stdin:
    m = re.match(r'\s+popup\s+([\d.]+)\s+(.*)', ln)
    if not m: print(ln.rstrip()); continue
    t, s = m.groups(); key = re.sub(r'\d+ of \d+|\[\-?\d+/\d+\]', '#', s)
    if key != last: print(f'  {t:>8}  {s}'); last = key
"
