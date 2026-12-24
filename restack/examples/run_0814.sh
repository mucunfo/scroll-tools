#!/bin/bash
# PHerc0814, 384 slices of the whole cross-section (one row of the table in README.md): download, repair, score before and after.
# The turns of this fit are closed rings, so it does not say which way the scroll winds; --hand -1 comes from bench/hand.py.   Other slices: Z="Z0 Z1" bash examples/run_0814.sh
set -e; cd "$(dirname "$0")/.."; PY=${PYTHON:-python3}
[ -f fit/PHerc0814/complete ] || $PY examples/fetch_fit.py PHerc0814_b1 fit/PHerc0814
[ -f ref/PHerc0814/complete ] || $PY bench/fetch_segments.py PHerc0814 20250804134230 ref/PHerc0814
$PY restack.py --fit fit/PHerc0814 --hand -1 --z ${Z:-4480 4864} --out out/PHerc0814 --work out/work0814 --um 9.362 \
  --pred https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/representations/predictions/surfaces/20250804134230-surface-20260413222639-surface-m7-L0-th0.2.zarr
$PY bench/score.py --ref ref/PHerc0814 --z ${Z:-4480 4864} fit/PHerc0814 out/PHerc0814
head -6 out/PHerc0814/changes.csv
