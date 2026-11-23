#!/bin/bash
# The full-length hybrid (OUT/h5_bp, OUT/h5_hp, all 5.03 h of SD1) with the 2 h runs' seed banks and whitening:
# a seed sees only window 0, which the two hybrids share.
#   h5_bp/cx               production: MountainSort5 at 5.5 (h2_bp/cx), circus-omp, shape floor 0.5
#   h5_bp/t45_peel_cos0    MountainSort5 at 4.5 (h2_bp/seed_ms5-t45), peel-e8, no shape floor
#   h5_hp/t45_peel_cos0    MountainSort5 at 4.5 (h2_hp/seed_ms5-t45), peel-e0, no shape floor
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
D=~/projects/spikeinterface-circus-omp-notes/wobble/design
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-11-07_09-29-59.csv
COMMON="--subject TTM-003 --experiment TTM-003-SD1 --pulses $PULSES --no-pulse-relax"
PEELENV="PYTHONPATH=$INV:$D:$D/peel_speed NUMBA_CACHE_DIR=$HOME/.cache/ttm-peel-numba OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"

run() {   # run NAME RUN SEEDDIR METHOD [--set ...]
    local name=$1 r=$2 seed=$3 method=$4; shift 4
    local R=$OUT/$name/$r
    mkdir -p $R
    for st in carry export; do
        ( cd $INV && env $PEELENV $PY param_sort.py $st "$@" $COMMON --binary $OUT/$name/binary --run $R \
            --bank $seed/bank0.npz --whitening $seed/whitening.npz --method $method ) >> $R/ttm-sort.log 2>&1 \
            || { echo "$name/$r $st failed"; return 1; }
    done
    echo "$name/$r done"
}

run h5_bp cx $OUT/h2_bp/cx circus-omp &
run h5_bp t45_peel_cos0 $OUT/h2_bp/seed_ms5-t45 peel-e8 --set cos_floor=0 &
run h5_hp t45_peel_cos0 $OUT/h2_hp/seed_ms5-t45 peel-e0 --set cos_floor=0 &
wait
echo "all done"
