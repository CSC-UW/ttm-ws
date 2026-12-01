#!/bin/bash
# The 4.5 seed with the seed bank's snr floor at 4.5 on TTM-003-48H, in sortings_carry/t45s45 beside main:
# MountainSort5 at detect_threshold 4.5 (production 5.5) and seed_min_snr 4.5 (production 5.0), for the seed on
# window 0 and for the re-seeds every 12 windows. Everything else is main's: its binary, its whitening (copied),
# the pulse table with the pulse rule on, the bad periods, circus-omp with the LocOMP fix, the multi-unit pass and
# the analyzer.
set -u
cd ~/projects/ttm-ws
PY=~/projects/ttm-ws/.venv/bin/python
INV=~/projects/ttm-ws/investigations/pipeline-reevaluation
S=/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry
R=$S/t45s45
PULSES=subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv
COMMON="--subject TTM-003 --experiment TTM-003-48H --pulses $PULSES --binary $S/main/binary --run t45s45"
FLOOR="--set detect_threshold=4.5 --set seed_min_snr=4.5"

mkdir -p $R
[ -e $R/whitening.npz ] || cp -p $S/main/whitening.npz $R/whitening.npz
for st in seed carry export analyzer; do
    echo "[$(date +%F' '%T)] $st" >> $R/ttm-sort.log
    PYTHONPATH=~/projects/ttm-ws/packages/ttm/src $PY $INV/param_sort.py $st $FLOOR $COMMON >> $R/ttm-sort.log 2>&1 \
        || { echo "$R $st failed"; exit 1; }
    echo "$R $st done"
done
echo "all done"
