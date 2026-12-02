#!/bin/bash
# circus-omp with its selection held to the amplitude bounds (../omp_gated.py), with the matcher floor raised, and
# with units that accept almost nothing left unmatched until a probe window (../retire_units.py), on the template
# hybrid with runs.sh's settings (--no-pulse-relax). Banks and whitening are t45s45_cx's (MountainSort5 at 4.5,
# seed floor 4.5) or cx's (production seed). Each run is scored by score.py and score_pulses.py.
#   t45s45_cxg          circus-omp-gated, match_snr_floor 2.5
#   t45s45_cx_mf45      circus-omp, match_snr_floor 4.5
#   t45s45_cxg_mf45     circus-omp-gated, match_snr_floor 4.5
#   t45s45_cx_ret       circus-omp, a unit retired after 2 windows under 100 accepted spikes, all matched in window 6
#   t45s45_cxg_ret      circus-omp-gated with t45s45_cx_ret's retirement
#   cxg                 cx's bank, circus-omp-gated
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
BIN=/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/v2_aligned/hybrid_binary
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/template_hybrid
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv
COMMON="--subject TTM-003 --experiment TTM-003-48H --pulses $PULSES --no-pulse-relax --binary $BIN"

carry() {   # carry RUN SEEDRUN METHOD [arguments]
    local R=$OUT/$1 S=$OUT/$2 method=$3; shift 3
    mkdir -p $R
    ( cd $INV && PYTHONPATH=$INV:$HOME/projects/ttm-ws/packages/ttm/src $PY param_sort_variants.py carry "$@" \
        $COMMON --run $R --bank $S/bank0.npz --whitening $S/whitening.npz --method $method ) >> $R/ttm-sort.log 2>&1 \
        || { echo "$R carry failed"; return 1; }
    echo "$R carry done"
    ( cd $INV/template_hybrid && PYTHONPATH=$HOME/projects/ttm-ws/packages/ttm/src $PY score.py $R \
        && PYTHONPATH=$HOME/projects/ttm-ws/packages/ttm/src $PY score_pulses.py $R ) >> $R/score.log 2>&1 \
        || { echo "$R score failed"; return 1; }
    echo "$R scored"
}

carry t45s45_cxg t45s45_cx circus-omp-gated &
carry t45s45_cx_mf45 t45s45_cx circus-omp --set match_snr_floor=4.5 &
carry t45s45_cxg_mf45 t45s45_cx circus-omp-gated --set match_snr_floor=4.5 &
carry t45s45_cx_ret t45s45_cx circus-omp --retire 100,2,6 &
carry t45s45_cxg_ret t45s45_cx circus-omp-gated --retire 100,2,6 &
carry cxg cx circus-omp-gated &
wait
echo "all done"
