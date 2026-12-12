#!/bin/sh
# 30 Nov 2026: runs 2 and 3 again at 4/10/20 ms (27 Nov's were slowed by C: filling), main 7b84819, AF-first as before.
for i in 2 3; do
  sh /c/FathomScan-tmp/bench_nov26/run.sh fast_${i}b exp=4000,10000,20000
done
echo ALL DONE
