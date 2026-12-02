#!/bin/bash
# circus-omp with its selection held to the amplitude bounds (omp_gated.py), with and without units that accept
# almost nothing left unmatched until a probe window (retire_units.py, 100 spikes in 2 windows, all matched every
# 6), and with the matcher floor raised to 4.5, on windows 0 to 23 of TTM-003-48H. Everything else is the t45s45
# trial's: its seed bank and whitening, its re-seed sorts (read, not re-run), main's binary, the pulse table with
# the pulse rule on and the bad periods. Carry only; compared with t45s45's carry over the same windows.
#   t45s45_cxg            circus-omp-gated, match_snr_floor 2.5
#   t45s45_cxg_ret        circus-omp-gated, retirement
#   t45s45_cxg_mf45_ret   circus-omp-gated, match_snr_floor 4.5, retirement
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
S=/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry
T=$S/t45s45
OUT=/Volumes/scratch/gfindlay/ttm_pipeline_reeval/native_48h
PULSES=$PWD/subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv
COMMON="--subject TTM-003 --experiment TTM-003-48H --pulses $PULSES --binary $S/main/binary --windows 0-23
        --bank $T/bank0.npz --whitening $T/whitening.npz --reseed-sorts $T/reseed_sorts
        --set detect_threshold=4.5 --set seed_min_snr=4.5 --method circus-omp-gated"

carry() {   # carry RUN [arguments]
    local R=$OUT/$1; shift
    mkdir -p $R
    ( cd $INV && PYTHONPATH=$INV:$HOME/projects/ttm-ws/packages/ttm/src $PY param_sort_variants.py carry "$@" \
        $COMMON --run $R ) >> $R/ttm-sort.log 2>&1 || { echo "$R carry failed"; return 1; }
    echo "$R carry done"
}

carry t45s45_cxg &
carry t45s45_cxg_ret --retire 100,2,6 &
carry t45s45_cxg_mf45_ret --retire 100,2,6 --set match_snr_floor=4.5 &
wait
echo "all done"
