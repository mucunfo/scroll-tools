#!/bin/bash
# PHercParis4, 384 slices of the whole cross-section (the first rows of the table in README.md): download, repair, score before and after.
# Longer slices or others: Z="Z0 Z1" bash examples/run_paris4.sh
set -e; cd "$(dirname "$0")/.."; PY=${PYTHON:-python3}; Z=${Z:-16640 17024}; D=data/PHercParis4; O=out/PHercParis4
$PY examples/fetch_paris4.py $D --z $Z
P=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/representations/predictions/surfaces/20260411134726-surface-20260413222639-surface-m7-L2-th0.2.zarr
$PY restack.py --fit $D/fit --umbilicus $D/umbilicus.json --pred $P --z $Z --out $O --work out/workParis4
$PY bench/rivals.py --fit $D/fit --umbilicus $D/umbilicus.json --pred $P --z $Z --out $O/rivals --work out/workParis4
$PY bench/score.py --ref $D/patches --umbilicus $D/umbilicus.json --radius --z $Z $D/fit $O/rivals/snap $O/rivals/snap_unstack $O
