---
title: Subject TTM-001
updated: 2026-12-11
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
| `TTM-001-48H` (named `TTM-NOD` until 2026-11-03) | `2026-05-27_09-07-52` (48.3 h, two Open Ephys experiments with a 58 s gap) | blosc-zstd and WavPack stores, 625 Hz and 125 Hz LFPs, `experiment_params.json`, SWA stores and figures, EMG store and figures, the MountainSort5 and Kilosort4 sortings and the matching-pursuit production sort under `sortings_seed42_pcafix/`, viz bundle, curation manifests |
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
