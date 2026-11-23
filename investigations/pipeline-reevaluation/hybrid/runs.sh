#!/bin/bash
# The hybrid's band x matcher runs: runs.sh NAME SECONDS
# Builds OUT/NAME_bp (300-6000) and OUT/NAME_hp (high-pass only), seeds and carries circus-omp on each (cx/),
# then peel on each with cx's bank and whitening (peel/: peel-e8 on 300-6000, peel-e0 on the high-pass band).
set -u
NAME=$1; SECONDS_=$2
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
H=~/projects/ttm-ws/investigations/pipeline-reevaluation/hybrid
INV=$(dirname $H)
D=~/projects/spikeinterface-circus-omp-notes/wobble/design
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-11-07_09-29-59.csv
COMMON="--subject TTM-003 --experiment TTM-003-SD1 --pulses $PULSES --no-pulse-relax"
PEELENV="PYTHONPATH=$INV:$D:$D/peel_speed NUMBA_CACHE_DIR=$HOME/.cache/ttm-peel-numba OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"

one_band() {
    local band=$1 fm=$2 peel=$3
    local B=$OUT/${NAME}_$band
    mkdir -p $B/cx $B/peel
    ( cd $H && $PY build.py ${NAME}_$band $fm $SECONDS_ ) > $B/build.log 2>&1 || { echo "$band build failed"; return 1; }
    for st in seed carry export; do
        $PY -m ttm.cli.sort $st $COMMON --run $B/cx --binary $B/binary >> $B/cx/ttm-sort.log 2>&1 || { echo "$band cx $st failed"; return 1; }
    done
    echo "$band cx done"
    for st in carry export; do
        ( cd $INV && env $PEELENV $PY peel_sort.py $st $COMMON --run $B/peel --binary $B/binary --bank $B/cx/bank0.npz \
            --whitening $B/cx/whitening.npz --method $peel ) >> $B/peel/ttm-sort.log 2>&1 || { echo "$band peel $st failed"; return 1; }
    done
    echo "$band peel done"
}

one_band bp 6000 peel-e8 &
P1=$!
one_band hp none peel-e0 &
P2=$!
wait $P1 $P2
echo "all done"
