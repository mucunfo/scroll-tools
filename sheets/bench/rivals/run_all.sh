#!/bin/bash
# Every rival row of the tables, from nothing: reference and crop of the block, official track graph (two densities), official GrowPatch, ATLAS-30K, scores.
#
#   VILLA=villa/spiral-fitting VILLA_PY=python-with-its-requirements VC_BIN=folder-with-vc-binaries ATLAS=meta.parquet rivals/run_all.sh BLOCK...
#
# About 25 minutes of processor time per block. What is finished is skipped, so it can be stopped and started again. Variables that are not set skip that rival.
set -e; cd "$(dirname "$0")/.."; W=${SHEETS_BENCH_WORK:-work}; export SHEETS_BENCH_WORK=$W; PY=${PY:-python3}
T="--erode 10 --top 10,30,60,100 --seeds 9000 --batch 40 --budget 440 --grow=--coarse-mask-mode,support"
score() { $PY score.py "$1" "$2" "$W/out/$1/$2/tifxyz" --local --cost "$W/out/$1/$2/cost.json" --quiet; }
for b in "$@"; do
  [ -f "$W/ref/$b.npz" ] || $PY reference.py "$b"; $PY crop.py "$b"
  if [ -n "$VILLA" ]; then
    $PY rivals/tracks.py "$b" "$W/out/$b/tracks" --villa "$VILLA" --python "${VILLA_PY:-$PY}" $T; score "$b" tracks
    $PY rivals/tracks.py "$b" "$W/out/$b/tracks_dense" --villa "$VILLA" --python "${VILLA_PY:-$PY}" --stride-v 32 --stride-h 8 $T; score "$b" tracks_dense
  fi
  if [ -n "$VC_BIN" ]; then $PY rivals/growpatch.py "$b" "$W/out/$b/growpatch" --bin "$VC_BIN" --round 20 --params '{"generations":20}' --budget 440; score "$b" growpatch; fi
  if [ -n "$ATLAS" ]; then $PY rivals/atlas.py "$b" "$W/out/$b/atlas" --meta "$ATLAS"; score "$b" atlas; fi
done
