#!/bin/sh
# 1 Dec 2026: B3 (slot 2) and B4 (slot 3), whole tissue area at 10x (the holder's high-Y clamp removed by the user:
# guard Y <= 72600 for these runs), 3/10/20 ms full LED, focus frames 3 ms. B3 hand-focused at 24141.6.
export GUARD_Y_MAX=72600
sh /c/FathomScan-tmp/obj10x_dec/run.sh b3_full2 z0=24141.6 areas_um="36934,26039,59685,72163"
sh /c/FathomScan-tmp/obj10x_dec/run.sh b4_full2 z0=24141.6 areas_um="70274,26159,85708,70666"
echo ALL DONE
