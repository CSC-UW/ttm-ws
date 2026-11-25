#!/bin/bash
# t45_cx's MountainSort5 sort (detect_threshold 4.5) with the seed bank's snr floor at 4.5 (production 5.0),
# then the carries of runs.sh on that bank. The sort in t45_cx/seed_sort is reused (ttm.carry.sort_window reads
# a sort already in seed_sort/), so only the floor differs from t45_cx and t45_peel_cos0. The circus-omp carry
# shares the seed's run directory and so sets the same floor (the carry does not use it), or ttm-sort refuses a
# carry_params.json that differs from the seed's.
#   t45s45_cx              circus-omp, shape floor 0.5
#   t45s45_peel_cos0       peel-e8, no shape floor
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

S=$OUT/t45s45_cx
mkdir -p $S
[ -e $S/seed_sort ] || ln -s $OUT/t45_cx/seed_sort $S/seed_sort
( cd $INV && $PY param_sort.py seed --set seed_min_snr=4.5 $COMMON --run $S ) >> $S/ttm-sort.log 2>&1 \
    || { echo "$S seed failed"; exit 1; }
echo "$S seed done"

carry() {   # carry RUN METHOD [--set ...]
    local R=$OUT/$1 method=$2; shift 2
    mkdir -p $R
    ( cd $INV && env $PEELENV $PY param_sort.py carry "$@" $COMMON --run $R \
        --bank $S/bank0.npz --whitening $S/whitening.npz --method $method ) >> $R/ttm-sort.log 2>&1 \
        || { echo "$R carry failed"; return 1; }
    echo "$R carry done"
}

carry t45s45_cx circus-omp --set seed_min_snr=4.5 &
carry t45s45_peel_cos0 peel-e8 --set cos_floor=0 &
wait
echo "all done"
