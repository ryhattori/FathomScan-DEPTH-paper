#!/bin/sh
# 1 Dec 2026: B1 (slot 2) and B2 (slot 3), whole tissue area at 10x, corrected flats, 3/10/20 ms; B1 focused 24093.5
export GUARD_Y_MAX=72600
sh /c/FathomScan-tmp/obj10x_dec/run.sh b1_full z0=24093.5 areas_um="37494,24916,58691,72289"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b1_full
sh /c/FathomScan-tmp/obj10x_dec/run.sh b2_full z0=24093.5 areas_um="70178,24062,91423,68666"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b2_full
echo ALL DONE
