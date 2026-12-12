---
title: Subject TTM-002
updated: 2026-12-11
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
