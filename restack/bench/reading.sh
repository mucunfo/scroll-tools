#!/bin/bash
# One band of the reading test of bench/INK.md, from download to ink maps: the fit, the snap and the two modes of restack, then every page read on each of them.
#     bash bench/reading.sh PHercParis4 17280                    # also PHerc0841 14464 and PHerc0814 3584; the bands are in bench/reading_pages.json
#     python bench/reading.py table                              # when all bands are read; --round 1 or 2 for one round
# Needs ../ink/requirements.txt too.  2 to 3 hours and 3.3 GB of memory per band on a shared machine with 4 cores; a run that was stopped goes on where it was.
set -e; cd "$(dirname "$0")/.."; PY=${PYTHON:-python3}; S=$1; Z="$2 $(($2 + 384))"; O=out/meshes/$1_$2; D=data/reading; mkdir -p $O $D
B=https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com; P=$B/$S/representations/predictions/surfaces
case $S in
PHercParis4) F=data/PHercParis4/fit; [ -f $F/meta.json ] || $PY examples/fetch_paris4.py data/PHercParis4 --z $Z --skip-z 11000 12500
             cp data/PHercParis4/umbilicus.json $D/PHercParis4_umbilicus.json; A="--umbilicus data/PHercParis4/umbilicus.json"; P=$P/20260411134726-surface-20260413222639-surface-m7-L2-th0.2.zarr;;
PHerc0841)   F=fit/PHerc0841; [ -f $F/complete ] || $PY examples/fetch_fit.py PHerc0841 $F; A="--hand -1"; U="--um 9.366"; P=$P/20250821151531-surface-20260413222639-surface-m7-L0-th0.2.zarr;;
PHerc0814)   F=fit/PHerc0814; [ -f $F/complete ] || $PY examples/fetch_fit.py PHerc0814_b1 $F; A="--hand -1"; U="--um 9.362"; P=$P/20250804134230-surface-20260413222639-surface-m7-L0-th0.2.zarr;;
*) echo "no labelled pages for $S"; exit 1;;
esac
[ -f $O/restack/report.json ] || $PY restack.py --fit $F $A $U --pred $P --z $Z --out $O/restack --work $O/work
[ -f $O/local/report.json ] || $PY restack.py --fit $F $A $U --pred $P --z $Z --mode local --out $O/local --work $O/work
[ -f $O/rivals.ok ] || { $PY bench/rivals.py --fit $F $A --pred $P --z $Z --out $O/rivals --work $O/work; touch $O/rivals.ok; }
$PY bench/reading.py read --data $D --band $S:$2 --out out/reading fit=$F snap=$O/rivals/snap local=$O/local restack=$O/restack
rm -rf $O/work
