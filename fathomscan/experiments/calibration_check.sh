#!/bin/sh
# After the lattice calibration was applied (apply_lattice_calibration.py):
# one scan of area1 with the development tree and the corrected calibration,
# seam-straddling reference frames at every one of its seams, then the seam
# ground truth - against rep3's 1.76 um (delivered) / 1.50 um (stage lattice).
#   sh calibration_check.sh <dev code root> <tag>
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
DEV="$1"
TAG="${2:-cal1}"
export FATHOMSCAN_RUNS="D:\\FathomScan-data\\from_C_ZaberScope\\replicate_2026-09-30\\fathomscan_runs"
BASE="D:\\FathomScan-data\\from_C_ZaberScope\\replicate_2026-09-30"
cd "/c/Users/USER/FathomScan-paper/experiments"
mkdir -p logs
echo "=== $TAG $(date +%T)"
timeout 1800 "$PY" run_gui_scan.py "$DEV" "$TAG" > "logs/$TAG.out" 2>&1
grep -E "hardware did not|did not start|calibration for|Scan complete|scan finished after|total .* from Start|adaptive focus:|Traceback|Error" "logs/$TAG.out" | cut -c1-240
SCAN=$(ls -d "/d/FathomScan-data/from_C_ZaberScope/replicate_2026-09-30/fathomscan_runs/$TAG/scans/"scan_*/area1)
echo "seam frames $(date +%T)"
FATHOMSCAN_CODE="$DEV" timeout 900 "$PY" seam_reference.py "$(cygpath -w "$SCAN")" "$BASE\\seam_reference_$TAG" > "logs/seam_reference_$TAG.log" 2>&1
tail -1 "logs/seam_reference_$TAG.log"
echo "done $(date +%T)"
