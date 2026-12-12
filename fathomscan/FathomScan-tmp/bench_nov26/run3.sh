#!/bin/sh
# 27 Nov 2026: three repeat one-click runs on the 25 Nov brain at 4/10/20 ms (the paper's speed exposures), main 9cccd00,
# each from Auto focus on slide 1's largest section (as nov26_2).
for i in 1 2 3; do
  sh /c/FathomScan-tmp/bench_nov26/run.sh fast_$i exp=4000,10000,20000
done
echo ALL DONE
