#!/bin/sh
# 1 Dec 2026: B2 (slot 3) again, its rectangle 2 mm longer at the holder end (the b2_full scan cut its end row)
export GUARD_Y_MAX=72600
sh /c/FathomScan-tmp/obj10x_dec/run.sh b2_full2 z0=24093.5 areas_um="70178,24062,91423,70666"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b2_full2
echo ALL DONE
