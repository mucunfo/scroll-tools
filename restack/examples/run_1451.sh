#!/bin/bash
# PHerc1451, three bands of 384 slices scored against fibres traced by hand: download, repair, score.
set -e; cd "$(dirname "$0")/.."; PY=${PYTHON:-python3}; D=data/PHerc1451; P=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1451/representations/predictions/surfaces/20260319101107-surface-20260413222639-surface-m7-L2-th0.2.zarr
[ -f $D/complete ] || $PY examples/fetch_1451.py $D
for z in 1122 2688 5952; do e=$((z + 384))
  $PY restack.py --fit $D/fit_$z --hand 1 --pred $P --z $z $e --out out/PHerc1451_$z --work out/work1451
  $PY bench/rivals.py --fit $D/fit_$z --hand 1 --pred $P --z $z $e --out out/PHerc1451_$z/rivals --work out/work1451
  $PY bench/score.py --ref $D/fibres --lines 0.25 --z $z $e $D/fit_$z out/PHerc1451_$z/rivals/snap out/PHerc1451_$z/rivals/snap_unstack out/PHerc1451_$z
done
