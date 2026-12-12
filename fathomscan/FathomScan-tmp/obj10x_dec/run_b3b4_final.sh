#!/bin/sh
# 1 Dec 2026, last round: B3 (slot 2) rescanned out to the coverslip end (ceiling 74500 for it, user OK'd), B4 (slot 3)
# rescanned in this seating, then z-stacks over both slides' three red sections. B3 focused 24106.7.
GUARD_Y_MAX=74500 sh /c/FathomScan-tmp/obj10x_dec/run.sh b3_full3 z0=24106.7 areas_um="36434,26039,60185,74163"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b3_full3
GUARD_Y_MAX=72600 sh /c/FathomScan-tmp/obj10x_dec/run.sh b4_full4 z0=24106.7 areas_um="70274,26159,85708,70666"
powershell.exe -NoProfile -ExecutionPolicy Bypass -File 'C:\FathomScan-tmp\obj10x_dec\move_run.ps1' b4_full4
cd /c/FathomScan-tmp/obj10x_dec
GUARD_Y_MAX=74500 "/c/Users/USER/miniconda3/envs/zaberscope/python.exe" stack_sections.py B3 2 b3_full3 2>&1 | grep -v Warn > logs/stacks_B3.out; tail -4 logs/stacks_B3.out
GUARD_Y_MAX=72600 "/c/Users/USER/miniconda3/envs/zaberscope/python.exe" stack_sections.py B4 3 b4_full4 2>&1 | grep -v Warn > logs/stacks_B4.out; tail -4 logs/stacks_B4.out
echo ALL DONE
