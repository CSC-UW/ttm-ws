---
title: Subject TTM-002
updated: 2026-12-18
---

# TTM-002

`experiments/TTM-002-48H.toml` (named `TTM-002-SD` until 2026-11-03) describes the session `2026-09-24_09-03-22` at
`/Volumes/tetrode/TTM2/2026-09-24_09-03-22/Record Node 102` (moved there on
2026-10-19 from the old share, where it sat one directory deeper, next to
TTM2's October sessions). The session carries three streams (IMU, the
64-channel `acquisition_board`, memory usage); `get_recording` picks the
headstage stream by name. The light schedule (09:00 on, 21:00 off), the
novel-objects window (day two, 09:00 to 14:00) and the bad channel CH22 were
confirmed by Graham Findlay on 2026-10-21.

The archived `structure.oebin` originally named all 64 acquisition-board
channels with a blank string (an Acquisition Board plugin bug, documented
in `docs/developer_notes/openephys_blank_channel_names.md`); it was repaired
in place on 2026-10-21 with the original kept as `structure.oebin.orig`, and
spikeinterface now reads the session. The products under
`<data_root>/TTM-002/TTM-002-48H/` that were made outside this repository
from a renamed mirror were set aside on 2026-12-11: `delta.idelta.zarr`
(2026-10-02) is now `delta.idelta.made_2026-10-02_outside_ttm-ws.zarr`, and
`experiment_params.json` was rewritten by `ttm-experiment-params`.

The session was converted here on 2026-12-11 (`ttm-convert`) to
`2026-09-24_09-03-22.blosc-zstd.zarr` (400.2 GB, compression ratio 1.67),
in a session directory on `/ssd-raid0` behind a symlink under `data_root`.
Its `slice_table.csv` has one recording of 48.23 h and no timestamp
glitches. The channel ids are the oebin names (`CH40`, `CH38`, ...), so
`badChannels` matches CH22.

`ttm-bad-periods` flags 197 intervals. TT1, TT3, TT4 and TT16 are each
flagged for 1.37 to 1.46 % of the session, and their longest intervals (5 to 13 min,
from 51427, 98437, 146992, 148209 and 150915 s) coincide, as the
even-channel tetrodes' do on TTM-003. TT12 is flagged for 0.51 %, mostly
from 90642 to 93968 s, on all four wires and correlated across them; this
falls in the novel-objects window. TT14 is flagged for 0.56 %, and every
other tetrode for less than 0.2 %. The manifest's `emgTetrodes` are TT5, TT8 and TT12, as on
TTM-003.

The manifest lists two periodic signals for `ttm-sort` to subtract: the
300-sample clock cycle seen on TTM-003, and bursts of about 2 ms at 7.75 kHz
on all channels, free-running at 20.021 to 20.047 Hz in 60 s blocks at nine
times over the session (`results/train_probe_2026-09-24_09-03-22.txt`,
from `investigations/periodic-signals/train_probe.py`). TTM-003's manifest
gives 20.04 to 20.09 Hz, so TTM-002's `freqHz` is set lower, 20.01 to
20.06 Hz. The 42 h block falls in one of TT14's bad periods (151020 to
151374 s), and there the burst-triggered 5 to 12 kHz power is largest on
two of its wires, CH10 and CH14, at 1003 and 529 times their median.

The 625 Hz and 125 Hz LFPs, the SWA stores, the IMU stores and
`synthetic_emg_methods.zarr` (TT5, TT8 and TT12: CH63, CH39 and CH1) were
made on 2026-12-11 and 2026-12-14.

`sortings_carry/main_pre_2026-12-16`, named `main` until 2026-12-18, is
`ttm-sort all --run main` at 473c546, run from 2026-12-11 to 2026-12-12
with no pulse table. The binary stage subtracted 3,479,231 of the
3,479,261 bursts found and the 300-sample cycle; 42 of its 2894 blocks
left some channels or tetrodes as they were. The seed sort gave 89
units, 68 after the snr floor and merging. The export holds 163.25 M
spikes of 140 units over 97 windows. 97 units have 1000 spikes or more,
on all 16 tetrodes; 39 have none and 4 have 115 to 137. Unit 2064 is
flagged as periodic (`periodic_locks.csv`). The run took 669 GB, 612 GB
of it the binary. The binary was deleted on 2026-12-15 to free
`/ssd-raid0`, leaving 57 GB. The analyzer reads its traces from it, so
viewing traces or computing new waveform extensions needs `ttm-sort
binary --run main_pre_2026-12-16` to write a new one first (not compared
with the deleted one).

Of the empty units, 34 were added by the re-seed after window 84 (151200
to 153000 s). Its MountainSort5 sort runs on the whole window, and TT14 is
inside bad periods for 342 s of it: the sort found 94 clusters on TT14, 93
of them with most of their spikes in those periods. The carry rejects
fits inside bad periods, and in windows 85, 86, 87 and 90 these units
took 0 to 7 of the 6.9 to 8.3 M fits per window. The other 5 were added by the
re-seed after window 96, the last window, so they were never matched.
Windows 28, 54 and 81 to 84 hold the spans where the even-channel
tetrodes are flagged together and have 9.9 to 15.5 M fits, against 5.2 to
8.3 M in the others, with 17,926 to 1,979,279 of them over the amplitude
guard.

On 2026-12-18 `sortings_carry/main` was renamed `main_pre_2026-12-16`,
named for the day the re-sorts at f92c627 began, and
`sortings_carry/resort`, made by `ttm-sort all --run resort` at f92c627
from 2026-12-17 to 2026-12-18 with no pulse table, was renamed `main`.
The code at f92c627 cuts bad periods out of the seed and re-seed sorts,
takes each unit's template from all its spikes in the window, and does
not re-seed after the last window (`docs/sorting_pipeline.md`, steps 4
and 6). The run's binary stage, run again from the store, subtracted the
same 3,479,231 of 3,479,261 bursts. The seed sort kept 68 units, as
before, and re-seeds added 27. The export holds 163.90 M spikes of 95
units, none empty, on all 16 tetrodes, against 163.25 M of 140 units in
`main_pre_2026-12-16`; the 16 multi-unit units, one per tetrode in
`sorting_mua/` (`docs/sorting_pipeline.md`, step 8), hold 8.68 M more
events. Unit 2020 is flagged as periodic. The run takes 668 GB, 612 GB
of it the binary. Its comparison with `main_pre_2026-12-16` is in
`investigations/seed-template-sampling/README.md`. The paths recorded in
both runs were rewritten to their new names.

`viz_bundle/` was built on 2026-12-14 with `ttm-viz-bundle
--sortings-subdir sortings_carry --sorting main --sorting-folder
sorting`, from the run then named `main`. On 2026-12-18 its
`spikes.parquet`, the only part taken from a sorting, was rebuilt with
the same command from the new `main`, leaving out unit 2020 as flagged
periodic: 163.60 M spikes of 94 units.
