---
title: Re-evaluating the tetrode sorting pipeline
updated: 2026-11-24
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
- `hybrid/` builds and scores a hybrid of the whole pipeline on
  TTM-003-SD1 (its README).
- `shape_floor_snr.py` bins a carry window's fits by snr and gives the
  share the shape floor (cosine 0.5) rejects in each bin.

SD1's real sorts are in
`/nvme/neuropixels/tetrode_data/2026-11-07_09-29-59/sortings_carry/`:
`main` (300 to 6000 Hz, circus-omp, the production sort of 2026-11-10),
`peel` (`peel-e8` on `main`'s binary, whitening and seed bank), `hp`
(high-pass only, circus-omp) and `hp_peel` (`peel-e0` on `hp`'s binary,
whitening and seed bank), all with SD1's pulse table, `--no-pulse-relax` and
its bad periods.
