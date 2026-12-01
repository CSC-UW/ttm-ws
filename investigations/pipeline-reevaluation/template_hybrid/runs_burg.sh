#!/bin/bash
# The four carries with peel of runs.sh and runs_seedfloor.sh again, with the noise fit signed off for a peel
# carry (2026-12-01): peelmatch's Burg's method on 60 pieces of 1 s spread over each window ("peelpkg-burg" in
# ../peel_matcher.py), in place of peel_si's default estimator on each window's first 60 s. Banks, whitening and
# other settings as before; peelmatch's kernel is a byte copy of the peel_fast2.py those runs used.
#   peel_burg               cx's seed bank and whitening, shape floor 0.5
#   peel_cos0_burg          cx's seed bank and whitening, no shape floor
#   t45_peel_cos0_burg      t45_cx's seed bank and whitening, no shape floor
#   t45s45_peel_cos0_burg   t45s45_cx's seed bank and whitening, no shape floor
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
D=~/projects/spikeinterface-circus-omp-notes/wobble/design
BIN=/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/v2_aligned/hybrid_binary
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/template_hybrid
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv
COMMON="--subject TTM-003 --experiment TTM-003-48H --pulses $PULSES --no-pulse-relax --binary $BIN"
PEELENV="PYTHONPATH=$INV:$D:$D/peel_speed:$HOME/projects/peel/src NUMBA_CACHE_DIR=$HOME/.cache/ttm-peelmatch-numba OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1"

carry() {   # carry RUN SEEDRUN [--set ...]
    local R=$OUT/$1 S=$OUT/$2; shift 2
    mkdir -p $R
    ( cd $INV && env $PEELENV $PY param_sort.py carry "$@" $COMMON --run $R \
        --bank $S/bank0.npz --whitening $S/whitening.npz --method peelpkg-burg ) >> $R/ttm-sort.log 2>&1 \
        || { echo "$R carry failed"; return 1; }
    echo "$R carry done"
}

carry peel_burg cx &
carry peel_cos0_burg cx --set cos_floor=0 &
carry t45_peel_cos0_burg t45_cx --set cos_floor=0 &
carry t45s45_peel_cos0_burg t45s45_cx --set cos_floor=0 &
wait
echo "all done"
