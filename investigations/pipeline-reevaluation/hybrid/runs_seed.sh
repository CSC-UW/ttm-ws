#!/bin/bash
# Seed-sorter variants on a hybrid binary: runs_seed.sh NAME (e.g. h2_bp)
# OUT/NAME/seed_<variant>: seed_sort.py --seed-sorter <variant>, then the production carry (circus-omp) and export.
set -u
NAME=$1
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid
B=$OUT/$NAME
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-11-07_09-29-59.csv
COMMON="--subject TTM-003 --experiment TTM-003-SD1 --pulses $PULSES --no-pulse-relax --binary $B/binary"

one() {
    local v=$1 R=$B/seed_$1
    mkdir -p $R
    ( cd $INV && $PY seed_sort.py seed --seed-sorter $v $COMMON --run $R ) >> $R/ttm-sort.log 2>&1 || { echo "$v seed failed"; return 1; }
    for st in carry export; do
        $PY -m ttm.cli.sort $st $COMMON --run $R >> $R/ttm-sort.log 2>&1 || { echo "$v $st failed"; return 1; }
    done
    echo "$v done"
}

for v in ${VARIANTS:-ks4 ms5-t45 ms5-white}; do one $v & done
wait
echo "all done"
