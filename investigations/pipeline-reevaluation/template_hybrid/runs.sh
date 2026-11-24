#!/bin/bash
# The SD1 hybrid's variants on the carry bake-off's template hybrid (TTM-003-48H windows 0 to 11 on the aligned
# reference, 21 planted templates; investigations/carry-bakeoff, "Ground truth"), with the SD1 runs' settings
# (--no-pulse-relax), 48H's pulse table and bad periods. Seeds sort the hybrid's window 0.
#   cx              MountainSort5 at 5.5, circus-omp, shape floor 0.5 (production)
#   t45_cx          MountainSort5 at 4.5, circus-omp, shape floor 0.5
#   peel            cx's seed bank and whitening, peel-e8, shape floor 0.5
#   peel_cos0       cx's seed bank and whitening, peel-e8, no shape floor
#   t45_peel_cos0   t45_cx's seed bank and whitening, peel-e8, no shape floor
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
D=~/projects/spikeinterface-circus-omp-notes/wobble/design
BIN=/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/v2_aligned/hybrid_binary
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/template_hybrid
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv
COMMON="--subject TTM-003 --experiment TTM-003-48H --pulses $PULSES --no-pulse-relax --binary $BIN"
PEELENV="PYTHONPATH=$INV:$D:$D/peel_speed NUMBA_CACHE_DIR=$HOME/.cache/ttm-peel-numba OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"

seed() {   # seed RUN [seed_sort.py arguments]
    local R=$OUT/$1; shift
    mkdir -p $R
    if [ $# -gt 0 ]; then
        ( cd $INV && $PY seed_sort.py seed "$@" $COMMON --run $R ) >> $R/ttm-sort.log 2>&1
    else
        $PY -m ttm.cli.sort seed $COMMON --run $R >> $R/ttm-sort.log 2>&1
    fi || { echo "$R seed failed"; return 1; }
    echo "$R seed done"
}

carry() {   # carry RUN SEEDRUN METHOD [--set ...]
    local R=$OUT/$1 S=$OUT/$2 method=$3; shift 3
    mkdir -p $R
    ( cd $INV && env $PEELENV $PY param_sort.py carry "$@" $COMMON --run $R \
        --bank $S/bank0.npz --whitening $S/whitening.npz --method $method ) >> $R/ttm-sort.log 2>&1 \
        || { echo "$R carry failed"; return 1; }
    echo "$R carry done"
}

( seed cx && { carry cx cx circus-omp & carry peel cx peel-e8 & carry peel_cos0 cx peel-e8 --set cos_floor=0 & wait; } ) &
( seed t45_cx --seed-sorter ms5-t45 && { carry t45_cx t45_cx circus-omp & carry t45_peel_cos0 t45_cx peel-e8 --set cos_floor=0 & wait; } ) &
wait
echo "all done"
