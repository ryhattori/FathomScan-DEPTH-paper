#!/bin/sh
# B4 (slot 3) in this seating; the guard's ceiling 74500 only because the stage starts at Y 73654 (B3's last row)
GUARD_Y_MAX=74500 sh /c/FathomScan-tmp/obj10x_dec/run.sh b4_full5 z0=24106.7 areas_um="70274,26159,85708,70666"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b4_full5
cd /c/FathomScan-tmp/obj10x_dec
GUARD_Y_MAX=74500 "/c/Users/USER/miniconda3/envs/zaberscope/python.exe" stack_sections.py B4 3 b4_full5 2>&1 | grep -v Warn > logs/stacks_B4.out; tail -5 logs/stacks_B4.out
echo ALL DONE
