#!/bin/bash
# A control for runs_burg.sh, which changed two things at once against the first carries with peel: Burg's
# method in place of the default estimator, and 60 pieces of 1 s spread over each window in place of its first
# 60 s. This carry keeps the default estimator and takes the spread pieces ("peelpkg-yw-spread" in
# ../peel_matcher.py), on t45s45_cx's seed bank and whitening with no shape floor, as t45s45_peel_cos0 and
# t45s45_peel_cos0_burg.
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

R=$OUT/t45s45_peel_cos0_ywspread S=$OUT/t45s45_cx
mkdir -p $R
( cd $INV && env $PEELENV $PY param_sort.py carry --set cos_floor=0 $COMMON --run $R \
    --bank $S/bank0.npz --whitening $S/whitening.npz --method peelpkg-yw-spread ) >> $R/ttm-sort.log 2>&1 \
    && echo "$R carry done" || echo "$R carry failed"
