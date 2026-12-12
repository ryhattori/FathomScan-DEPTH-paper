#!/bin/sh
cd /c/FathomScan-tmp/round26_5596722
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
export QT_QPA_PLATFORM=offscreen TMP=E:/tmp_tests TEMP=E:/tmp_tests
for s in measure.py td_signal.py fig6e_data.py fig6e_images.py extent3d.py; do
  echo "== $s $(date +%T)"; "$PY" $s 2>&1 | grep -v Warn | tail -6
done
echo CHAIN_DONE
