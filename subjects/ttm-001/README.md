---
title: Subject TTM-001
updated: 2026-12-21
---

# TTM-001

16-tetrode Open Ephys subject. Manifests in `experiments/`; the pipeline that
consumes them is `docs/pipeline.md`.

Raw acquisitions: `/Volumes/tetrode/TTM1/<session>/` (moved from
`/Volumes/neuropixel_archive/tetrode_data/<session>/` on 2026-10-19 and the old
location emptied on 2026-10-20; the investigations' scripts and notebooks still
name it).

| Experiment | Session | What exists on the server |
|---|---|---|
| `TTM-001-48H` (named `TTM-NOD` until 2026-11-03) | `2026-05-27_09-07-52` (48.3 h, two Open Ephys experiments with a 58 s gap) | blosc-zstd and WavPack stores, 625 Hz and 125 Hz LFPs, `experiment_params.json`, SWA stores and figures, EMG store and figures, bad periods, the MountainSort5 and Kilosort4 sortings and the matching-pursuit production sort under `sortings_seed42_pcafix/`, the main sort under `sortings_carry/`, viz bundles, curation manifests |
| `TTM-Test` | `2026-05-19_18-09-51` (three 60 s recordings) | `slice_table.csv`, `experiment_params.json` |

Everything under `sortings_seed42_pcafix/` and the method findings are
documented in `investigations/spike-sorting/` and `investigations/zarr-compression/`.
`notebooks/subj01.ipynb` is the early exploration notebook.

Products written before 2026-10-19 were made by the per-script drivers that
the `ttm-*` entry points replaced; the entry points reproduce the same
outputs from the same library functions, and `experiment_params.json` was
rewritten by `ttm-experiment-params` (same values, relative paths).

`scripts/train_subtraction_test.py` runs `ttm.periodic_subtraction` on
60 s blocks of TTM-001-48H at 1, 12, 26 and 40 h, with the 9.88 Hz train
(`investigations/periodic-signals/README.md`) as a burst signal (freqHz
9.87 to 9.885 Hz, carrierHz 7000 to 9500 Hz, windowMs 2.5 and 4.0) after
the 300-sample cycle, on 300 to 6000 Hz traces with the global median
(`results/train_subtraction_test_2026-05-27_09-07-52.txt`, 2026-12-11). In
each block it subtracts 592 or 593 bursts and leaves no tetrode as it was.
The peak to peak of each channel's mean over the train's events is 0.41
to 0.56 noise sd (median over channels) and at most 1.16 to 1.91 sd
before, and 0.08 to 0.10 and at most 0.13 to 0.20 sd after. The energy
within 0.5 ms of the events, over the same span 50 ms later, falls from
a median of 1.009 to 1.053 to one of 0.994 to 1.031, but its largest value
over channels hardly moves (1.15 to 1.42 before, 1.14 to 1.40 after), so
what is left on those channels varies from event to event. The mean over
the events stands out from its noise from 0.5 ms before the event to
1.5 ms after it. The subtraction changes the traces only in 6.5 ms spans
that start 2.5 ms before an event; at 40 h, four spans start 98.8 ms
from the nearest event the script measured, one train period less the
2.5 ms, at events the script's detection missed (587 measured, 593
subtracted).

Since 2026-12-14 the manifest lists the train, as well as the 300-sample
cycle, as a signal for `ttm-sort`'s binary stage to subtract. The stages
and terms below (binary stage, seed, re-seed, carry, snr floor, amplitude
guard) are described in `docs/sorting_pipeline.md`.

The acquisition has no IMU stream (both experiments record only the
Acquisition Board and its memory usage), so there is no IMU store.
`bad_periods/` holds 16 intervals, the longest 8 s. The EMG store was
written on 2026-06-01 from TT1, TT8 and TT16 (CH40, CH39 and CH26) and
carries no attributes. On the 30 min at 10 h, `ttm-emg` at def4050
gives values of the store's two estimators that correlate with the
stored ones at r = 0.99994 for per_window, with the same median, and
r = 0.99991 for global (`scripts/emg_store_check.py`,
`results/emg_store_check_2026-05-27_09-07-52.txt`). The global medians
differ, 0.439 against 0.412, because that estimator z-scores each channel
over its whole input (`_compute_global_corr` in `emg_from_lfp`): the
30 min here, each experiment in the store.

The two LFPs, the EMG and the SWA stores keep the 57.66 s gap between
the experiments on their time axes, at 100858.28 s.
`bad_periods/bad_periods.csv` and the sortings count frames of the
concatenated store, with no gap: from frame 3,025,748,403 on, session
time is frames / 30 kHz plus 57.6579 s (`slice_table.csv`, `gap_s`).

`sortings_carry/main_pre_2026-12-16`, named `main` until 2026-12-21, is
`ttm-sort all --run main` at def4050, run from 2026-12-14 to 2026-12-15
with no pulse table. `sortings_carry` is a symlink to
`/ssd-raid0/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_carry`;
the stores stay on `/nvme`. The binary stage works in 60 s blocks
(`periodic_subtraction.csv` in the run) and subtracted the 300-sample
cycle on every channel of all 2898. It subtracts a burst of the train
only if another is found one train period away. It subtracted 1,716,395:
592 or 593 in 2799 of the 2897 full blocks and 578 to 591 in the other
98. The 4,953 detections in the 7000 to 9500 Hz band without such a
neighbour, at most 42 in a block, were not subtracted. At 9.8747 to
9.8777 Hz the train has 1,716,563 to 1,717,084 bursts over the store, so
168 to 689 of them are left in the binary.

The block that holds the junction of the two experiments (frame
3,025,748,403) subtracted 592 bursts. Its mean cycle is taken over both
experiments. Over its last 1.72 s, the start of the second experiment,
the mean 300-sample cycle left in the binary is 1.67 noise sd peak to
peak on CH25, the largest over channels, against at most 0.63 to 0.82 on
any channel in four other 1.72 s spans and 0.81 for a 301-sample cycle
over the same span (`scripts/junction_cycle.py`,
`results/junction_cycle_main.txt`).

The seed sort gave 113 units, 76 after the snr floor and merging, and
the eight re-seeds added 33. The carry put 196 fits in all over the
amplitude guard, at most 158 in window 49. The export holds 195.47 M
spikes of 109 units over 97 windows. The 5 units added by the re-seed
after window 96, the last window, have no spikes, as on TTM-002. The
other 104 have at least 53,000 spikes each, and each tetrode has 4 to 10
of them. No unit is flagged as periodic (`periodic_locks.csv` in the
run). The run took 683 GB, 622 GB of it the binary. The binary was
deleted on 2026-12-15 to free `/ssd-raid0`, leaving 61 GB. The analyzer
reads its traces from it, so viewing traces or computing new waveform
extensions needs `ttm-sort binary --run main_pre_2026-12-16` to write a
new one first. The re-sort below built its binary again with an
unchanged binary stage; its `periodic_subtraction.csv` and
`whitening.npz` are byte-identical to this run's.

Units persist across the junction. In 30 min bins aligned to it, in the
run then named `main`, the log rates of the 90 units active in both bins
next to it correlate at r = 0.947, the 28th lowest of 95 adjacent pairs
(median 0.971), and no unit is active in only one of those two bins
(`scripts/boundary_rates.py`, `results/boundary_rates_main.txt`). The
five lowest pairs straddle 6.52, 12.52, 18.52, 30.52 and 42.52 h of the
store, each 58 s after units added by a re-seed start. Re-seeded units
start at 6.5, 12.5, 18.5, 24.5, 30.5, 36.5 and 42.5 h.

On 2026-12-21 `sortings_carry/main` was renamed `main_pre_2026-12-16`,
named for the day the re-sorts at f92c627 began, and
`sortings_carry/resort`, made by `ttm-sort all --run resort` at f92c627
from 2026-12-18 to 2026-12-19 with no pulse table, was renamed `main`.
The code at f92c627 cuts bad periods out of the seed and re-seed sorts,
takes each unit's template from all its spikes in the window, and does
not re-seed after the last window (`docs/sorting_pipeline.md`, steps 4
and 6). The run's binary stage, run again from the store, subtracted the
same 1,716,395 bursts. The seed sort kept 73 units, against 76, and the
seven re-seeds added 32, against 28; `main_pre_2026-12-16`'s eighth
re-seed, after the last window, added 5 units with no spikes. No seed or
re-seed window has bad periods, so the 3 seed units fewer come from the
templates: with every spike, three more pairs of clusters reach the
merge bar of 0.95. The export holds 195.43 M spikes of 105 units, none
empty, on all 16 tetrodes, against 195.47 M of 109 units (104 with
spikes) in `main_pre_2026-12-16`; the 16 multi-unit units, one per
tetrode in `sorting_mua/` (`docs/sorting_pipeline.md`, step 8), hold
6.96 M more events. No unit is flagged as periodic. The run takes 682
GB, 622 GB of it the binary. Its comparison with `main_pre_2026-12-16`
is in `investigations/seed-template-sampling/README.md`. The paths
recorded in both runs were rewritten to their new names.

`viz_bundle/` was built on 2026-12-15 with `ttm-viz-bundle
--sortings-subdir sortings_carry --sorting main --sorting-folder
sorting` (104 units, no IMU), from the run then named `main`. On
2026-12-21 its `spikes.parquet`, the only part taken from a sorting, was
rebuilt with the same command from the new `main`: 195.43 M spikes of
105 units. The bundle of `blosc-43200s-train3600s` from 2026-06-11 is
kept as `viz_bundle_blosc-43200s-train3600s_2026-06-11/`.
