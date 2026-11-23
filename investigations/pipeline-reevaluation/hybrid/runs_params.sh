#!/bin/bash
# Carry variants on a hybrid run's seed bank and whitening: runs_params.sh NAME RUN METHOD [--set key=value ...]
# OUT/NAME/RUN: param_sort.py carry and export with those CarryParams overrides and matcher, on the seed bank
# and whitening of OUT/NAME/$SEEDRUN (default cx).
set -u
NAME=$1; RUN=$2; METHOD=$3; shift 3
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
D=~/projects/spikeinterface-circus-omp-notes/wobble/design
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid
B=$OUT/$NAME
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-11-07_09-29-59.csv
PEELENV="PYTHONPATH=$INV:$D:$D/peel_speed NUMBA_CACHE_DIR=$HOME/.cache/ttm-peel-numba OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"
R=$B/$RUN
SEEDRUN=${SEEDRUN:-cx}
mkdir -p $R
for st in carry export; do
    ( cd $INV && env $PEELENV $PY param_sort.py $st "$@" --subject TTM-003 --experiment TTM-003-SD1 --pulses $PULSES \
        --no-pulse-relax --binary $B/binary --run $R --bank $B/$SEEDRUN/bank0.npz --whitening $B/$SEEDRUN/whitening.npz \
        --method $METHOD ) >> $R/ttm-sort.log 2>&1 || { echo "$NAME/$RUN $st failed"; exit 1; }
done
echo "$NAME/$RUN done"
