#!/bin/sh
# a fresh replay copy of a whole-brain scan (no cache), its slides prepared by the current code as during a scan
# (atlasprep), then the after-scan replay.  $1 label, $2 the scan folder, $3 the copy's name
cd "C:/FathomScan-tmp/round14"
PY="/c/Users/USER/miniconda3/envs/fathomscan-depth/python.exe"
SRC="${2:-D:/FathomScan-data/from_C_ZaberScope/scan_20261020_153221}"
R="C:/FathomScan-tmp/replay_${3:-endscan}"
"$PY" make_replay_copy.py "$SRC" "$R" "2000-01-01 00:00:00" > /dev/null
export QT_QPA_PLATFORM=offscreen
SLIDES=$(for d in "$R"/*/; do [ -f "$d/stitched_ch385.tif" ] && echo "${d%/}"; done)
if [ -n "$REPLAY_ENDSCAN" ]; then SLIDES=$(echo "$SLIDES" | head -n -1); fi   # the last prepared at the scan's end
( cd "${REPLAY_CODE:-C:/Users/USER/FathomScan}" && timeout 900 "$PY" -m fathomscan.atlasprep --channel 385 $SLIDES 2>&1 ) \
  | grep '"prepared"' | "$PY" -c "
import sys, json
for ln in sys.stdin:
    d = json.loads(ln[ln.index('{'):])['prepared']
    print(f\"  prep {d['folder'][-5:]}: sections {d['sections']}, find {d['find_s']} s, DEPTH {d['depth_s']} s\")
"
timeout 900 "$PY" -u replay.py "$R" "$1" 2>&1 | grep -v "^20[0-9][0-9]-" | "$PY" -c "
import sys, re
last = None
for ln in sys.stdin:
    m = re.match(r'\s+popup\s+([\d.]+)\s+(.*)', ln)
    if not m: print(ln.rstrip()); continue
    t, s = m.groups(); key = re.sub(r'\d+ of \d+|\[\-?\d+/\d+\]', '#', s)
    if key != last: print(f'  {t:>8}  {s}'); last = key
"
