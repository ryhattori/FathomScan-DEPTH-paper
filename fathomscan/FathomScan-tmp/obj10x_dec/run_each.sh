#!/bin/sh
# B2 and B3 each from its own focus height (1 Dec 2026: B2 reseated and hand-focused at 24099.1; B3 at 24132.0)
sh /c/FathomScan-tmp/obj10x_dec/run.sh b2_2 z0=24099.1 areas_um="38303,24062,59548,65852"
sh /c/FathomScan-tmp/obj10x_dec/run.sh b3_2 z0=24132.0 areas_um="68809,26039,91560,65852"
echo ALL DONE
