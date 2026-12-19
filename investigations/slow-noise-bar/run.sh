#!/bin/bash
# The slow noise bar on TTM-003-48H, as run on 2026-12-18 on tononi-2.
set -euo pipefail
PY="nice -n 19 env PYTHONPATH=/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/packages/ttm/src /Users/gfindlay@ad.wisc.edu/projects/ttm-ws/.venv/bin/python"
S=/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry
SCALE=$S/noisescale_slow12h/noise_scale.csv   # rand-rem-ws investigations/ttm-noise-timescales/results/scale_table_TTM-003-48H.csv, sha256 ab163255

# One 60 s piece per window inside one hand-scored bout of the window's kind, clear of pulses and of
# TT4 to TT12's bad periods. The deprivation (NOD.Wake) is windows 48 to 57.
$PY pick_pieces.py /Volumes/tetrode/TTM3/2026-10-20_09-02-12/48H-Hypnogram-YawenYang.csv \
    ../../subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv \
    /nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/bad_periods/bad_periods.csv results/pieces_48h.csv \
    NOD.Wake:Wake:50 NOD.Wake:Wake:53 Spont.Wake:Wake:28 Spont.Wake:Wake:87 NREM:NREM:12 NREM:NREM:59 \
    REM:REM:11 REM:REM:64

# circus-omp (the carry's gated selection) and admission on the native traces and the two surrogates,
# at main's bar and at the table's, after checking that the amplitude references reproduce every
# saved reason of the eight windows.
$PY surrogate_fits.py $S/main $SCALE results/pieces_48h.csv results/surrogates_48h.csv --check \
    | tee results/check_48h.txt
$PY piece_agreement.py $S/main results/pieces_48h.csv results/surrogates_48h.csv results/piece_agreement_48h.csv
$PY summarize.py results/pieces_48h.csv results/surrogates_48h.csv results/surrogates_48h_summary.csv
$PY effective_bar.py results/pieces_48h.csv results/surrogates_48h.csv results/effective_bar_48h.csv
