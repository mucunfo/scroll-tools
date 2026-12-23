#!/bin/bash
# 384 slices of PHerc0814, whole cross-section, before and after.  About 20 minutes on 4 cores, 3 GB of memory, 60 MB of downloads for the fit.
set -e; cd "$(dirname "$0")/.."
[ -d fit/PHerc0814 ] || python examples/fetch_fit.py PHerc0814_b1 fit/PHerc0814
python restack.py --fit fit/PHerc0814 --z 3712 4096 --out out/PHerc0814 --work out/work0814 --um 9.362 \
  --pred https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0814/representations/predictions/surfaces/20250804134230-surface-20260413222639-surface-m7-L0-th0.2.zarr
