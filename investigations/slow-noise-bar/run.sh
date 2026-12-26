#!/bin/bash
# The slow noise bar on TTM-003-48H, as run on 2026-12-18 and 2026-12-21 on tononi-2.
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

# The real carry (2026-12-21). noisescale_slow12h is `ttm-sort carry --noise-scale` with the table above, run
# on 2026-12-18 and 19 (its ttm-sort.log); its analyzer stage ran on 2026-12-21. main here is the run named
# main on 2026-12-21, the one the table and the pieces above were made on.
R=$S/noisescale_slow12h
$PY ../periodic-signals/compare_cleaned.py $S/main $R results/carry_vs_main_48h
$PY ../periodic-signals/replicate_summary.py results/carry_48h_summary.csv \
    slow12h=results/carry_vs_main_48h dither_full=../periodic-signals/results/dither_full_48h

# Cross-tetrode coincidences of the units' spikes by scored state: the run's, main's, the run's alone,
# main's alone, and the shared ones.
$PY cross_tetrode.py $R $S/main /Volumes/tetrode/TTM3/2026-10-20_09-02-12/48H-Hypnogram-YawenYang.csv \
    results/cross_tetrode_48h

# Native and negated fits, with their frames, on a 60 s piece of each deprivation window and of ten
# windows of spontaneous wake, at main's bar and the table's; their cross-tetrode correlation beside the
# runs' spikes in the same pieces. The frames (162 MB) stay out of the repository.
ARGS=""
for w in $(seq 48 57); do ARGS="$ARGS NOD.Wake:Wake:$w"; done
for w in 3 10 16 22 28 34 64 72 80 87; do ARGS="$ARGS Spont.Wake:Wake:$w"; done
$PY pick_pieces.py /Volumes/tetrode/TTM3/2026-10-20_09-02-12/48H-Hypnogram-YawenYang.csv \
    ../../subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv \
    /nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/bad_periods/bad_periods.csv results/wake_pieces_48h.csv $ARGS
TIMES=/tmp/claude-295375638/s/662177834774/scratchpad/wake_fit_times_48h.npz
$PY surrogate_fits.py $S/main $SCALE results/wake_pieces_48h.csv results/wake_fits_48h.csv \
    --traces native negated --times $TIMES
$PY wake_coincidence.py results/wake_pieces_48h.csv $TIMES $R $S/main results/wake_coincidence_48h.csv

# Foreign templates (2026-12-21): ten 60 s pieces per state, the wake pieces above with NREM and REM
# pieces in ten windows each; on each of TT4 to TT12, main's bank alone and with one template from
# another tetrode per cosine band, at main's bar and the table's. The fits' frames (in the scratch
# directory below) stay out of the repository.
ARGS="NREM:NREM:3 REM:REM:4 NREM:NREM:10 REM:REM:11 NREM:NREM:16 REM:REM:18 NREM:NREM:22 REM:REM:27 NREM:NREM:34 REM:REM:38 NREM:NREM:41 REM:REM:42 NREM:NREM:64 REM:REM:64 REM:REM:71 NREM:NREM:72 REM:REM:79 NREM:NREM:80 REM:REM:86 NREM:NREM:90"
$PY pick_pieces.py /Volumes/tetrode/TTM3/2026-10-20_09-02-12/48H-Hypnogram-YawenYang.csv \
    ../../subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv \
    /nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/bad_periods/bad_periods.csv results/sleep_pieces_48h.csv $ARGS
$PY -c "import pandas as pd; pd.concat([pd.read_csv('results/sleep_pieces_48h.csv'), pd.read_csv('results/wake_pieces_48h.csv')]).to_csv('results/state_pieces_48h.csv', index=False)"
FOREIGN=/tmp/claude-295375638/s/662177834774/scratchpad/foreign_48h
$PY foreign_fits.py $S/main $SCALE results/state_pieces_48h.csv $FOREIGN
cp ${FOREIGN}.csv ${FOREIGN}_donors.csv results/
$PY foreign_summary.py results/state_pieces_48h.csv $FOREIGN results/foreign_48h $SCALE

# The slow level with the sleep of part of the recording left out (2026-12-25), on the noise traces of the
# seed templates that rand-rem-ws 0b0477a saved.
SEED=/Users/gfindlay@ad.wisc.edu/projects/rand-rem-ws/investigations/ttm-noise-timescales/results/noise_seed
T=/nvme/neuropixels/tetrode_data
$PY sleepless_span.py $SEED TTM-003-48H $T/2026-10-20_09-02-12/bad_periods/bad_periods.csv \
    /Volumes/tetrode/TTM3/2026-10-20_09-02-12/48H-Hypnogram-YawenYang.csv results/sleepless_span_48h.csv
$PY sleepless_span.py $SEED TTM-003-48H-2 $T/2026-11-03_09-01-38/bad_periods/bad_periods.csv \
    /Volumes/tetrode/TTM3/2026-11-03_09-01-38/48H-2-Hypnogram-YawenYang.csv results/sleepless_span_48h2.csv

# The carry on the factors from one sort (2026-12-25): noisescale_seed12h is `ttm-sort noise-scale`, `carry
# --slow-noise`, `export` and `analyzer` on TTM-003-48H-2 (its ttm-sort.log).
S2=$T/2026-11-03_09-01-38/sortings_carry
$PY ../periodic-signals/compare_cleaned.py $S2/main $S2/noisescale_seed12h results/carry_vs_main_48h2
$PY ../periodic-signals/replicate_summary.py results/carry_48h2_summary.csv seed12h=results/carry_vs_main_48h2
$PY cross_tetrode.py $S2/noisescale_seed12h $S2/main \
    /Volumes/tetrode/TTM3/2026-11-03_09-01-38/48H-2-Hypnogram-YawenYang.csv results/cross_tetrode_48h2
$PY label_swaps.py $S2/main $S2/noisescale_seed12h results/label_swaps_48h2.csv
$PY label_swaps.py $S/main $R results/label_swaps_48h.csv
