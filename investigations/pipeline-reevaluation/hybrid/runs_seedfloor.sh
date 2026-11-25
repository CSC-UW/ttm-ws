#!/bin/bash
# The 4.5 seed with the seed bank's snr floor at 4.5 (production 5.0), on the SD1 hybrid and on SD1 itself.
# Each seed reuses the MountainSort5 sort at 4.5 already in seed_ms5-t45/seed_sort (ttm.carry.sort_window reads
# a sort already in seed_sort/), so only the floor differs from seed_ms5-t45. detect_threshold=4.5 is set so
# carry_params.json names the sort used; with 11 windows no re-seed runs, so neither setting reaches a carry.
#   hybrid h2_bp/seed_ms5-t45s45     the seed bank and whitening (window 0, shared with h5_bp)
#   hybrid h5_bp/t45s45_peel_cos0    peel-e8, no shape floor
#   hybrid h5_bp/t45s45_cx           circus-omp, shape floor 0.5
#   SD1    seed_ms5-t45s45           on main's binary
#   SD1    t45s45_peel_cos0          peel-e8, no shape floor
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
D=~/projects/spikeinterface-circus-omp-notes/wobble/design
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid
SD1=/nvme/neuropixels/tetrode_data/2026-11-07_09-29-59/sortings_carry
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-11-07_09-29-59.csv
COMMON="--subject TTM-003 --experiment TTM-003-SD1 --pulses $PULSES --no-pulse-relax"
FLOOR="--set seed_min_snr=4.5 --set detect_threshold=4.5"
PEELENV="PYTHONPATH=$INV:$D:$D/peel_speed NUMBA_CACHE_DIR=$HOME/.cache/ttm-peel-numba OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"

seed() {   # seed RUN_DIR FROM_DIR BINARY
    local R=$1 from=$2 bin=$3
    mkdir -p $R
    [ -e $R/seed_sort ] || ln -s $from/seed_sort $R/seed_sort
    ( cd $INV && $PY param_sort.py seed $FLOOR $COMMON --binary $bin --run $R ) >> $R/ttm-sort.log 2>&1 \
        || { echo "$R seed failed"; return 1; }
    echo "$R seed done"
}

carry() {   # carry RUN_DIR SEED_DIR BINARY METHOD [--set ...]
    local R=$1 s=$2 bin=$3 method=$4; shift 4
    mkdir -p $R
    for st in carry export; do
        ( cd $INV && env $PEELENV $PY param_sort.py $st $FLOOR "$@" $COMMON --binary $bin --run $R \
            --bank $s/bank0.npz --whitening $s/whitening.npz --method $method ) >> $R/ttm-sort.log 2>&1 \
            || { echo "$R $st failed"; return 1; }
    done
    echo "$R done"
}

hybrid() {
    local s=$OUT/h2_bp/seed_ms5-t45s45
    seed $s $OUT/h2_bp/seed_ms5-t45 $OUT/h2_bp/binary || return 1
    carry $OUT/h5_bp/t45s45_peel_cos0 $s $OUT/h5_bp/binary peel-e8 --set cos_floor=0 &
    carry $OUT/h5_bp/t45s45_cx $s $OUT/h5_bp/binary circus-omp &
    wait
}

sd1() {
    local s=$SD1/seed_ms5-t45s45
    seed $s $SD1/seed_ms5-t45 $SD1/main/binary || return 1
    carry $SD1/t45s45_peel_cos0 $s $SD1/main/binary peel-e8 --set cos_floor=0
}

hybrid &
sd1 &
wait
echo "all done"
