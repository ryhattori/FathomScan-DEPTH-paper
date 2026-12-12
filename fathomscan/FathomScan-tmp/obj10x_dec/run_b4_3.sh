#!/bin/sh
export GUARD_Y_MAX=72600
sh /c/FathomScan-tmp/obj10x_dec/run.sh b4_full3 z0=24141.6 areas_um="70274,26159,85708,70666"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b4_full3
echo ALL DONE
