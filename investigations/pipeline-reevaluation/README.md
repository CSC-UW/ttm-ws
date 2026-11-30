---
title: Re-evaluating the tetrode sorting pipeline
updated: 2026-11-30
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
  (`peel-e8`): 6.6 M spikes. Versions 0.2.0 (the noise fit as its own
  function) and 0.3.0 (the fit on pieces spread over the recording, off by
  default) are equal on window 0 of `t45s45_peel_cos0`, and 0.2.0 also on
  window 0 of `hp_peel`. The package is in a private repository,
  `github.com/grahamfindlay/peelmatch` (0.3.0 with its MIT licence at
  992cfd9). Logs are in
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
- `peel_noise_windows.py` compares peel's noise fit on each window's first
  60 s, as the carry's per-tetrode matching makes it, with a fit on 60
  one-second pieces spread over the window, and the bank templates' snr in
  peel's units under each. On TTM-003-48H's `main` (96 windows, 60
  templates; per tetrode-window in `results_peel_noise_48h.csv`) the
  first-minute fit puts a template's snr at a median 1.00 of the spread
  fit's, 0.91 to 1.10 for 90 % of template-windows, beyond 20 % in 10 of
  1,342 tetrode-windows; the shift is common to a tetrode's templates
  (median range 0.014 within a tetrode-window). In window 54 the first
  minute holds an event on several tetrodes and puts snr at 0.20 to 0.79
  of the spread fit's on five of them. From one window to the next a
  template's snr moves by a median 5.7 % under first-minute fits (95th
  percentile 17.8 %) and 3.2 % under spread fits (10.9 %).
- `split_test.py` clusters each MountainSort5 seed cluster again on its own
  spikes (principal components and isosplit6) and reports the subclusters,
  with the planted units each holds on the two hybrids (`hybrid/README.md`,
  "A split test on the seed clusters").
- `blend_drift.py` recovers each window's raw template estimate from a
  carry's banks (before and after the 0.2 blend) and fits, per unit,
  estimate noise and drift per window, the Kalman gain they imply, and the
  window-to-window change over the recording.
- `pulse_shapes.py` measures on TTM-003-48H's `main` whether a sustained
  responder's spikes inside the laser pulses keep the shape of its spikes
  outside them, and `plot_pulse_shapes.py` draws its bin means;
  `peel_pulses.py` runs the `peelmatch` package on the same pulses, with
  the bank as it stands and with an in-pulse template for each driven
  unit ("Laser pulses on TTM-003-48H" below).

SD1's real sorts are in
`/nvme/neuropixels/tetrode_data/2026-11-07_09-29-59/sortings_carry/`:
`main` (300 to 6000 Hz, circus-omp, the production sort of 2026-11-10),
`peel` (`peel-e8` on `main`'s binary, whitening and seed bank), `hp`
(high-pass only, circus-omp) and `hp_peel` (`peel-e0` on `hp`'s binary,
whitening and seed bank), all with SD1's pulse table, `--no-pulse-relax` and
its bad periods.

## Laser pulses on TTM-003-48H

TTM-003-48H has 1,432 pulses of 207 ms at 9.8 mW, one per second in
trains of 58 to 60, in 24 of its 96 windows. The template hybrid's driven
units answer each pulse with three spikes near full size and then a train
at half size with the shape unchanged. The real driven cells do neither.

`pulse_shapes.py` takes each unit the carry called a sustained responder
in any window and its fits inside the pulses in every pulse window. The
matcher fits these units far more often than they spike: TT4's unit 7 has
98,109 fits inside pulses, 79,678 events once fits within 1.5 ms of each
other are joined, and 61,512 events with a negative peak of 4 noise sd
within 10 samples. The measures use the events with such a peak. Each
event's snippet is the whitened traces less the other units' accepted
fits, and the reference is the unit's mean accepted lead spike outside
pulses in the same window. Recomputed from the rebuilt residual, the
carry's snr of these fits comes out exactly as saved
(`results_pulse_shapes_48h_check.csv`). Figures are in
`/Volumes/scratch/gfindlay/ttm_pipeline_reeval/pulse_shapes/`.

Eight units fire many events inside the pulses: 7 and 2004 on TT4, 16 on
TT6, 26 and 28 on TT10, 29 and 30 on TT11, and 2005 on TT5. The four
others the carry called sustained in 2 or 3 windows (units 0, 1, 43 and
44) have 3 to 6 events with a peak per second inside pulses and no
measurable change. From 100 ms after onset to the offset
(`results_pulse_shapes_48h_shape.csv`, set `in`, bin `100 ms-offset`):

| Unit | Tetrode | Events | Scale | Under 0.6 | Cosine | Odd and even pulses | Synthetic | Troughs, largest wire first | Width at half depth, ms (outside) | Energy added |
|---|---|---|---|---|---|---|---|---|---|---|
| 7 | TT4 | 26,426 | 0.70 | 0.26 | 0.954 | 1.000 | 1.000 | 0.71, 0.69, 0.51, 0.55 | 0.22 (0.20) | 17.6 of 203 |
| 2004 | TT4 | 1,781 | 0.65 | 0.41 | 0.969 | 0.997 | 0.999 | 0.63, 0.59, 0.57, 0.53 | 0.30 (0.25) | 8.3 of 139 |
| 16 | TT6 | 3,316 | 0.58 | 0.58 | 0.961 | 0.998 | 1.000 | 0.59, 0.44, 0.44, 0.55 | 0.27 (0.27) | 11.0 of 138 |
| 26 | TT10 | 7,655 | 0.78 | 0.18 | 0.928 | 0.999 | 1.000 | 0.67, 0.68, 0.63, 0.65 | 0.27 (0.20) | 26.1 of 146 |
| 28 | TT10 | 7,120 | 0.81 | 0.20 | 0.995 | 0.999 | 1.000 | 0.80, 0.77, 0.76, 0.74 | 0.13 (0.14) | 1.1 of 161 |
| 29 | TT11 | 9,620 | 0.76 | 0.21 | 0.962 | 0.999 | 1.000 | 0.72, 0.77, 0.55, 0.71 | 0.25 (0.24) | 14.6 of 188 |
| 30 | TT11 | 4,218 | 0.66 | 0.38 | 0.962 | 0.998 | 1.000 | 0.68, 0.88, 0.67, 1.11 | 0.27 (0.26) | 12.9 of 138 |
| 2005 | TT5 | 1,817 | 0.69 | 0.29 | 0.976 | 0.997 | 0.999 | 0.63, 0.50, 0.58, 0.58 | 0.26 (0.22) | 6.1 of 125 |

Scale is the median least-squares scale of the outside mean in an event.
Cosine is between the events' mean and the outside mean; the next two
columns give the same cosine between the means of odd and of even
pulses, and for synthetic events (each real event's scale times the
outside mean, plus a stretch of the tetrode's traces with no fit near
it). Troughs are the events' mean over the outside mean on each wire, in
the recording's units. Energy added is what a template made of the
events' mean explains in an event beyond the scaled outside mean, in noise
variance, cross-validated over odd and even pulses, out of what the
scaled outside mean explains.

- Seven of the eight change shape inside the pulses: cosine 0.928 to
  0.976 where the noise allows 0.997 to 1.000. It holds in every window
  (the highest cosine of any window is 0.962 to 0.979,
  `results_pulse_shapes_48h_windows.csv`), for the events with no
  accepted fit of another unit within 90 samples, and for those with no
  other event of their unit within 90 samples. Unit 28 keeps its shape
  from 50 ms after onset.
- The change differs between units. Units 7, 16, 29, 30 and 2005 shrink
  unequally across wires (unit 7's third wire to 0.51 while its first is
  at 0.71); units 26 and 2004 broaden.
- From 100 ms on, events are 0.58 to 0.81 of full size, not half, with 18
  to 58 % under 0.6, and they shrink through the pulse (unit 7: 0.92,
  0.80, 0.72 and 0.70 from 5, 15, 50 and 100 ms after onset).
- Burst-tail spikes outside pulses, under 3 ms after the spike before,
  keep their shape and size (cosine 0.979 to 0.999, scale 0.96 to 1.01).
- Along the direction in which the events' mean differs from the outside
  mean, events from 100 ms on spread 0.18 to 0.26 (in units of their
  projection on the outside mean), against 0.13 to 0.17 for synthetic
  events of their mean's shape. Conjecture: most events carry the changed
  shape, and it varies further between events with size or time in the
  pulse.
- The first event of each pulse has cosine 0.82 to 0.89 with the outside
  mean for units 7, 26, 29 and 2004, and trough to peak 1.15 to 1.28 ms
  against 0.33 to 0.70 ms; for units 7, 26 and 2004 it is as large as the
  outside mean or larger (scale 1.01 to 1.69). Conjecture: several cells
  answer the onset at once, or the light adds an artefact.
- Negative peaks of 4 noise sd with no fit of any unit within 10 samples
  come at 2.0 to 3.3 per second inside pulses and 1.8 to 3.4 in control
  spans of the same length from 500 ms after onset
  (`results_pulse_shapes_48h_detect.csv`), so circus-omp's fits leave no
  population inside the pulses unfitted.

`peel_pulses.py` runs `peelmatch` (992cfd9, template ends ramped over 8
samples, noise fit on 60 pieces of 1 s spread over each window) on the
pulse trains of the five tetrodes. The share of the eight units' events
with a peak, from 15 ms after onset to the offset, that have a fit of the
same unit within 10 samples (`results_peel_pulses_48h_events.csv`):

| Unit | circus-omp, accepted | peel | In-pulse template | Its in-pulse rate | Its theta offset 10 | Its theta offset 0 |
|---|---|---|---|---|---|---|
| 7 | 0.816 | 0.486 | 0.685 | 0.832 | 0.957 | 0.993 |
| 2004 | 0.290 | 0.194 | 0.240 | 0.285 | 0.529 | 0.775 |
| 16 | 0.619 | 0.054 | 0.148 | 0.240 | 0.646 | 0.957 |
| 26 | 0.441 | 0.204 | 0.413 | 0.542 | 0.760 | 0.902 |
| 28 | 0.575 | 0.578 | 0.622 | 0.661 | 0.711 | 0.788 |
| 29 | 0.726 | 0.463 | 0.555 | 0.666 | 0.820 | 0.905 |
| 30 | 0.326 | 0.171 | 0.198 | 0.209 | 0.376 | 0.537 |
| 2005 | 0.354 | 0.126 | 0.203 | 0.272 | 0.587 | 0.878 |

The in-pulse template is the unit's mean event inside pulses from 15 ms
after onset over the other pulse windows, matched with the bank from onset
to 5 ms after offset. Each column to its right changes one more of that
template's priors: its expected rate set to the unit's rate of events
with a peak inside pulses (28 to 207 Hz) instead of 5 Hz, then its theta
offset lowered from 20; the bank keeps peel's defaults. circus-omp's
accepted fits have the pulse rule only in the windows where the carry
called the unit a sustained responder.

- Peel's obstacle in the pulses is its evidence threshold more than its
  amplitude floor. In peel's units the templates of the six driven units
  in window 24's bank have energy 41 to 73, and a spike enters only if it
  lowers the objective by its cost, about 38 at 5 Hz and theta offset 20,
  plus the amplitude penalty. An event at 0.7 of full size brings about
  half its template's energy, and an in-pulse template of the right shape
  has energy 24 to 51, under the cost for units 16, 26, 29 and 30.
- With the in-pulse template, its rate and its theta offset at 10, peel
  finds more of every driven unit's events than circus-omp accepts. Of
  its fits inside pulses, 0.64 to 0.89 per tetrode have a 4 sd peak
  within 10 samples, against 0.66 to 0.91 for circus-omp's accepted fits
  and 0.85 to 0.98 for peel with the bank alone
  (`results_peel_pulses_48h_peaks.csv`). The units that are not driven
  get no more fits inside pulses than with the bank alone, and fewer on
  four of the five tetrodes.
- How many of the added fits are false cannot be told on this recording.
  Left to run outside the pulses, the in-pulse templates at theta offset
  10 fit 7.6 to 45 events per second in the control spans, where the
  units' own templates fit 3.6 to 26 (`results_peel_pulses_48h_rates.csv`).
  Choosing the in-pulse templates' priors needs ground truth with in-pulse
  spikes of the real shapes and sizes.
