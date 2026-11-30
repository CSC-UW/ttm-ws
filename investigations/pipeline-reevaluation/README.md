---
title: Re-evaluating the tetrode sorting pipeline
updated: 2026-11-29
---

# Re-evaluating the tetrode sorting pipeline

Scripts for `docs/plans/2026-11-22_tetrode_pipeline_reevaluation.md`, which
holds the questions, the order of work and the results so far.

- `peel_matcher.py` registers peel as a carry matcher (`peel-e0`, template
  ends not ramped; `peel-e8`, ramped over 8 samples), read unchanged from
  `~/projects/spikeinterface-circus-omp-notes/wobble/design/` (or
  `PEEL_DESIGN`), and copies its two source files into a run directory with
  their md5s.
- `peel_sort.py` runs `ttm-sort` with peel registered; the environment it
  needs is in its docstring.
- `peel_package_check.py` compares the `peelmatch` package
  (`~/projects/peel`, commit fbdf055, its kernel byte for byte the design
  folder's `peel_fast2.py`) with the design folder's `peel_si` on windows
  of finished peel carries, through `ttm.carry.match_window`, and both
  with the fits each carry saved. Equal field by field on SD1 windows 0,
  5 and 10 of `t45s45_peel_cos0` (`peel-e8`) and window 0 of `hp_peel`
  (`peel-e0`), and on windows 0 and 6 of the template hybrid's `peel`
  (`peel-e8`): 6.6 M spikes. Logs are in
  `/Volumes/scratch/gfindlay/ttm_pipeline_reeval/peel_package_check/`.
- `hybrid/` builds and scores a hybrid of the whole pipeline on
  TTM-003-SD1 (its README).
- `template_hybrid/` runs the SD1 hybrid's variants on the carry
  bake-off's hybrid of clean templates and scores them by the SD1 rule
  (its README).
- `shape_floor_snr.py` bins a carry window's fits by snr and gives the
  share the shape floor (cosine 0.5) rejects in each bin.
- `rebuild_slices.py` replays a finished carry's template rebuilds from its
  saved spikes and counts how many would still have enough spikes if the
  rebuild saw only k 1-minute blocks of each window. On 48H-2 the replay
  matches the saved spike counts in all 4,605 unit-windows, and 4,558 of
  the 4,593 rebuilds hit the 500-spike cap.
- `split_test.py` clusters each MountainSort5 seed cluster again on its own
  spikes (principal components and isosplit6) and reports the subclusters,
  with the planted units each holds on the two hybrids (`hybrid/README.md`,
  "A split test on the seed clusters").
- `blend_drift.py` recovers each window's raw template estimate from a
  carry's banks (before and after the 0.2 blend) and fits, per unit,
  estimate noise and drift per window, the Kalman gain they imply, and the
  window-to-window change over the recording.

SD1's real sorts are in
`/nvme/neuropixels/tetrode_data/2026-11-07_09-29-59/sortings_carry/`:
`main` (300 to 6000 Hz, circus-omp, the production sort of 2026-11-10),
`peel` (`peel-e8` on `main`'s binary, whitening and seed bank), `hp`
(high-pass only, circus-omp) and `hp_peel` (`peel-e0` on `hp`'s binary,
whitening and seed bank), all with SD1's pulse table, `--no-pulse-relax` and
its bad periods.
