---
title: Re-evaluating the tetrode sorting pipeline
updated: 2026-12-08
---

# Re-evaluating the tetrode sorting pipeline

Scripts for `docs/plans/2026-11-22_tetrode_pipeline_reevaluation.md`, which
holds the questions, the order of work and the results so far.

Run directories are named as they were when each entry was written. On
2026-12-07 the `sortings_carry/main` of TTM-003-48H and of TTM-003-SD1
was renamed `main_t55s50` and the `t45s45_checkbefore_retire` of each
became `main`. The bank, whitening and re-seed paths in the
`carry_params.json` of 48H's `main`, `main_t55s50` and `main_noguard`
and of SD1's `main`, `main_t55s50` and `peel` were set to where those
files are now, and the paths recorded at the time are under
`inputs_before_rename`. SD1's `main_t55s50/binary` is a link to
`main/binary`, the path its analyzer records relative to itself. On
2026-12-08 the same was done for TTM-003-48H-2: its `main` became
`main_t55s50` and its `t45s45_checkbefore_retire` `main`, with the paths
in the `carry_params.json` of `main`, `main_t55s50`, `main_stockguard`
and `main_noguard` set likewise. Its analyzers record the binary as
`../../main/binary`, so no link was needed.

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
  window-to-window change over the recording. On the `main` carries of
  TTM-003-48H and TTM-003-48H-2 (55 and 48 units with 36 or more rebuilt
  windows), a unit's estimate changes from one window to the next by a
  median 0.83 to 1.12 and 0.64 to 1.44 times the change its estimate
  noise alone gives, by 3 h block, and by more than three times that in
  4.5 and 6.9 % of unit-windows. The estimate noise is a median 2.15 and
  3.96 times what averaging the spikes in white noise would give. Fitted
  as a random walk plus estimate noise, the changes imply a blend of a
  median 0.44 and 0.41 (10th to 90th percentile 0.31 to 0.59 and 0.33 to
  0.65) against the 0.2 used, but they partly revert (linearity a median
  0.46 and 0.36, where a random walk gives 1), so the model does not fit
  them well, and nothing here tests a blend on ground truth.
- `pulse_shapes.py` measures on TTM-003-48H's `main` whether a sustained
  responder's spikes inside the laser pulses keep the shape of its spikes
  outside them, and `plot_pulse_shapes.py` draws its bin means;
  `peel_pulses.py` runs the `peelmatch` package on the same pulses, with
  the bank as it stands and with an in-pulse template for each driven
  unit; `pulse_hybrid.py` plants two driven cells' spikes on other
  tetrodes in the same pulses to measure peel's found and false fits
  there, and `pulse_background.py` compares the tetrodes' in-pulse
  backgrounds ("Laser pulses on TTM-003-48H" below).
- `noise_fit_census.py` fits peel's noise model on every pulse window of a
  carry, on the window (60 pieces of 1 s) and inside the pulses (one piece
  of 4,096 samples per pulse from 15 ms after onset, about 8 s), with
  peelmatch's default estimator and with Burg's method (`ar_method`,
  peelmatch 0.4.0). On TTM-003-48H's `main` (24 windows; TT4, TT6, TT9,
  TT10, TT11; `results_noise_fit_census_48h.csv`) the default fails, its
  filter unstable, on 3 of 120 in-pulse fits (TT6 window 32 and TT4 window
  84 with a wire's level near 0, TT6 window 52 with a level a third of the
  window's) and on none of the 120 window fits; Burg fails on none of the
  240, largest root 0.95. Over the 117 in-pulse fits that do not fail, a
  wire's level under the default is 0.61 to 1.56 times its level in the
  window fit (5 to 95 %: 0.74 to 1.25); under Burg 0.90 to 1.05, a median
  0.98. So two default fits on so little data differ mostly by estimation
  error, and a default fit can fail silently: in peelmatch 0.3.0 the two
  failures with a level near 0 made peel take 510,706 and 555,413 fits in
  one pass where other windows give 3,300 to 3,800.
- `noise_fit_energy.py` asks what the choice of estimator changes for the
  matcher. On the same fits it computes each bank template's energy in
  peel's units and the noise spectrum each fit implies
  (`results_noise_fit_energy_48h_templates.csv`, `_spectra.csv`). On the
  window fits a wire's level under Burg is 0.90 of the default's at the
  median (5 to 95 %: 0.81 to 1.01), but between 300 and 3,000 Hz the two
  spectra agree within 2 % (Burg's is 1.00 to 1.02 times the default's).
  They differ above 7 kHz, where the noise is about 2,400 times weaker
  than in the spike band and Burg's spectrum is 0.69 of the default's at
  the median (0.46 to 1.02). The squared level of a stable autoregression
  is the geometric mean of its spectrum up to Nyquist, and above 7 kHz is
  53 % of that range at 30 kHz, so the band above the 6 kHz filter sets
  the difference in level (0.69 to the power 0.53 is 0.82 in variance,
  0.91 in level, against 0.90 measured). A template's energy depends on
  the spectrum where the template has power. Its ratio under the two
  estimators is 0.982 to 1.015 for every template but one, in every
  window (528 template-windows). The exception, TT4 unit 5, holds 1 % of
  its power above 7 kHz against 0.01 to 0.1 % for the others, and has
  1.05 to 1.27 times the energy under Burg. The in-pulse fits agree as
  closely (0.989 to 1.025 without unit 5), although the default's levels
  there wander. On the pulse hybrid with the window fit (the seven
  variants without the in-pulse fit, 15 ms after onset to offset), Burg
  against the default found 0.002 less to 0.008 more of the sized plants
  at the same theta (natively up to 0.012 more, and of the real plants up
  to 0.037 more) and fitted 0.96 to 1.21 times as many false spikes
  (median 1.03). Read at equal false rates, Burg found 0.018 less to
  0.002 more of the sized plants (unit 16 on TT4 0.010 to 0.018 less,
  elsewhere within 0.006) and 0.002 less to 0.017 more of the real ones
  (unit 16 on TT4 0.012 to 0.017 more, elsewhere within 0.009), so on
  that pair the sign depends on how the spikes were planted.
- `noise_fit_failures.py` and `noise_fit_energy_runs.py` look back at the
  carries that matched with peel (`peel_matcher.py`), which fitted each
  tetrode's noise on the first 60 s of each window with the default
  estimator and no check. Over the binaries of the SD1 runs, the SD1
  hybrids and the 48 h template hybrid (7 binaries, 64 windows, 1,024
  fits) none of those fits fails.
  `results_noise_fit_failures_peel_runs.csv` lists each fit once for
  every whitening file, and a binary's whitening files are the same
  whatever the seed. On SD1 and one of its hybrids, template energies
  under Burg are 0.994 to 1.014 of the default's for 95 % of
  template-windows, one
  template reaching 1.17 (`results_noise_fit_energy_runs_sd1_*.csv`). On
  the template hybrid they spread wider
  (`results_noise_fit_energy_runs_template_hybrid_*.csv`): 51 of 780 and
  72 of 936 template-windows lie outside 0.97 to 1.05, for two reasons.
  On TT8 wire 1 the default's fit on the first minute of windows 2 and 4
  states a variance 0.15 to 0.20 of what its filter leaves in quiet
  windows of the next two minutes, and that filter leaves 1.7 to 2.0
  times the power Burg's leaves; in `t45s45_peel_cos0` unit 34, largest
  on that wire, had 1.16 to 1.76 times its Burg energy in six windows.
  Fitted on 60 pieces spread over the same windows, the default behaves
  there as on the other wires (stated over left 1.15 to 1.25). And the
  default's spectrum between 3 and 7 kHz is 2 to 6 % above Burg's on TT4
  and TT12 (stated over left 1.2 to 1.5, Burg's 1.03 to 1.06), so the
  templates with power there (TT4 unit 9 or 10, with 0.2 to 0.6 % of its
  power above 7 kHz, and two large TT12 units) have 1.05 to 1.22 times
  the energy under Burg. So the comparisons of carries with peel on the
  template hybrid rest on noise fits that are off by several percent for
  some templates and by up to 1.76 times for one; the runs share their
  noise fits and differ in their banks. The pulse-window check above
  used spread pieces and does not show how far a first-minute fit can go.
  Carried again with Burg on spread pieces, and with the default on
  spread pieces as a control, the spread pieces lower GT20's and GT4's
  false fits, most in the bad windows, and Burg adds found to GT18
  (`template_hybrid/README.md`, "Peel's noise fit as signed off").
- On that hybrid, with spread pieces, the two estimators still differ in
  some templates' energies (`noise_fit_energy.py` on the four windows
  with pulses and TT4, TT8, TT9, TT11 and TT12, under the banks of
  `peel_cos0_burg` and `t45s45_peel_cos0_burg`;
  `results_noise_fit_energy_template_hybrid_*.csv`). Between 300 and
  3,000 Hz the spectra agree within 2 %, but between 5 and 7 kHz, inside
  the filter's roll-off, Burg's is 0.91 to 0.98 of the default's on TT4
  and TT12 (median 0.95 and 0.94), 0.93 to 1.00 on TT8 and TT11 and
  0.96 to 1.00 on TT9. 13 of 96 and
  18 of 108 template-windows have 1.03 to 1.32 times the energy under
  Burg: two large TT12 units (1.07 to 1.15, one of them GT18's template),
  a TT4 unit (1.11 to 1.32), a third TT12 unit in one bank, and another
  TT4 unit and a TT8 unit in the other (1.03 to 1.09). The rest lie at
  0.986 to 1.03. These are the units the first-minute fits flagged on
  TT4 and TT12, so there the difference comes from the estimator, not
  from fitting on the first minute. The agreement on 48 h's pulse windows
  above (within 2 % for all but one template) does not carry over to
  this hybrid of the same session's first 6 h, with its own binary,
  whitening and banks.
  `noise_fit_heldout.py` tests both fits on the same spread pieces moved
  15 s later (`results_noise_fit_heldout_template_hybrid.csv`; one file,
  since the banks share the whitening). Burg's filter leaves less power
  than the default's on all 80 wire-windows, by 1 to 15 % on TT4 (median
  3 %), 1 to 7 % on TT12 (median 4 %), up to 5 % on TT8 and TT11 (median
  1 %) and up to 1 % on TT9, and its squared level is 1.00 to 1.03 of
  what it leaves; the default's is 1.18 to 1.56 of it
  on TT4 and TT12 and 1.02 to 1.17 on TT9. Where the two differ, Burg's
  model fits held-out noise better.
- `runs_48h_seedfloor.sh` sorts TTM-003-48H with MountainSort5 at 4.5 and
  the seed bank's snr floor at 4.5, everything else `main`'s, in
  `sortings_carry/t45s45`, and `native_48h.py` puts two runs of one
  session side by side on the native data (its docstring). Against
  `main` (`results_native_48h_t45s45_*.csv`; both with stock selection
  and no retirement), `t45s45` has 110 sorted units against 60. On the
  tetrodes with clear units (TT4 to TT8, TT10 to TT12) it has 44 against
  39 and 118.9 million spikes against 115.9, and on TT15, which has
  known signal problems, 9 against 5. Over those tetrodes 29 units are
  the same in both (each holds 0.7 or more of the other's spikes), 14 of
  `t45s45`'s each hold 0.5 or more of one of `main`'s but less than 0.7
  back, and 3 are new (no unit of `main`, sorted or multi-unit, holds
  0.3 of their spikes). By their templates, autocorrelograms and
  amplitudes over the 48 h, one new unit is plausible (TT12's 47, 2.4
  million spikes, template cosine 0.93 to `main`'s 38 at about two
  thirds of its size, 0.26 of its spikes within 5 samples of one of
  `main`'s and 0.14 of one of 38's); the others are
  1,671 spikes with an ISI violation ratio of 20.6 (TT8's 2042) and a
  ringing waveform on TT15. Of the 14, most are the same neuron as in
  `main` (template cosine 0.98 to 0.99) with spikes divided differently
  between neighbours; on TT8 (two of `main`'s units) and TT5, re-seeds
  add units from hour 12 to 36 whose templates have cosine 0.88 to 0.99
  to a unit already sorted (figures from `native_48h_figures.py`).
  `reseed_template_cosines.py` shows why the re-seed added them: their
  whitened templates' best shift-cosine to the tetrode's bank was 0.55
  to 0.79, under `reseed_add_cos` 0.8, with the bank templates at 0.93
  to 0.998 to the mean of the next window's accepted spikes; from the
  same window's spikes the pairs have cosine 0.72 to 0.94 unwhitened and
  0.50 to 0.81 whitened. `reseed_ccg.py` and `reseed_ccg_fine.py` find
  no refractory gap between them and the units they resemble: within
  1.5 ms they fire together at 0.76 to 0.94 of the rate at 10 to 20 ms,
  against 0.82 to 1.97 for pairs of distinct units on the same
  tetrodes, with only the matcher's notch of about 0.5 ms at zero lag
  that the distinct pairs share; 28's rate did not drop when 2016
  appeared (25.9 to 26.9 Hz) while `main`'s 21 rose from 20.1 to 29.1
  Hz. So they may be neurons that `main` merges (conjecture).
  `reseed_one_or_two.py` tests 28 and 2016 in ways waveform adaptation
  cannot fake: 2016's channel peaks are 0.92, 0.72, 0.55 and 1.45 of
  28's (templates from the same window); 0.365 of 2016's spikes have a
  28 spike 2 to 15 ms before and 0.350 one after, against 0.263 by
  chance; and their 10 s rates correlate at 0.40. Its residual test
  overstates the difference (0.18 against 0.013): the pair events' lags
  were fitted and the controls' drawn at random, and it set two
  templates against one rather than against a blend of both at one
  time.
  `reseed_one_or_two_blend.py` (`results_reseed_one_or_two_blend.csv`)
  asks whether the events where two such units were fitted 0.5 to 1.5 ms
  apart hold two spikes or one spike fitted twice. From an hour before
  to 1.5 h after the start of the window that gave the templates, it
  fits each event in the unwhitened traces with both templates at their
  best alignment (one spike whose shape can lie between the two) and
  with both 0.5 to 1.5 ms apart at positive amplitudes, each searched
  over the 1.5 ms either side of the event, and takes the energy the
  second model removes beyond the first as a share of the smaller
  template's. For 28 and 2016 that is a median of 0.58 on 400 pair
  events, against 0.18 for each unit's spikes 3 to 10 ms into a burst,
  where adaptation would show, 0.08 and 0.11 for isolated spikes, and
  0.60 for isolated 28 spikes with a real isolated 2016 spike added 0.5
  to 1.5 ms away. The pair events' two-spike amplitudes are 0.98 and
  1.00, and on them the one-spike blend removes 0.025 of the single
  template's residual, as on isolated spikes (0.016 to 0.019). 26 and 27
  against 2015, 26 and 27 against 2029, and 13 and 15 against 2041 give
  0.33 to 0.80 for the pair events, 0.02 to 0.24 for burst spikes and
  0.37 to 0.76 for the added spikes; against 2029 there are only 56 and
  53 pair events, and 2029 has almost no bursts. A mixture of the
  added-spike and burst distributions matches the pair events with
  weight 0.66 to 1.00 on the added spikes (0.94 for 28 and 2016). So
  most near-coincident events hold two spikes, and the re-seed units are
  probably neurons that `main` merges with the units they resemble
  (conjecture). On TT1, TT2, TT9 and TT16 it has 36 units against 14 and
  8.6 million spikes against 6.5, and 19 of them are new, with a median
  rate of 0.11 Hz and snr of 3.6. On TT3, TT13 and TT14, which have no
  live spikes, it has 21 units against 2, with 1.4 million spikes and a
  median snr of 3.35. 39 of its units have under 100,000 spikes in the
  48 h, against 6 of `main`'s.
- `omp_gated.py` registers circus-omp with its selection held to the
  amplitude bounds ("gated"). The pinned circus-omp selects a template at
  each step when its amplitude estimate is over 0.25, whatever the
  bounds; the carry's matcher floor (`match_snr_floor`) only sets when it
  stops and which fits it returns. Gated, a template is selected only
  when its estimate is over max(0.25, its lower bound).
  `matcher_floor_timing.py` matches 60 s of a run's window on one tetrode
  at a time, on one core, at floors 2.5 to 4.5 with both selections, and
  admits the fits as the carry does, without pulses or bad periods. On
  windows 5 and 30 of `t45s45` and of `main`
  (`results_matcher_floor_timing_48h.csv`), stock selection at 2.5 takes
  68 to 219 s for the minute on TT3, TT13 and TT14, which accept 2 to 251
  spikes in it, against 10 to 11 s on TT4, 22 to 57 s on TT10 and 19 to
  92 s on TT9. Raising the floor with stock selection saves under 16 % of
  the time on TT4, TT9 and TT10 even at 4.5, and on the three dead
  tetrodes takes 19 to 77 s at 4.5. It also loses accepted spikes far
  above the floor: at 3.5, TT10 keeps 0.62 to 0.72 of the spikes accepted
  at 2.5 and TT9 0.32 to 0.56. Gated at 2.5 takes 3.6 to 6.6 s on the
  dead tetrodes, 6 s on TT4, 7 to 14 s on TT10 and 3 to 5 s on TT9, and
  keeps 0.95 to 0.96 of stock's accepted spikes on TT4, 0.68 to 0.82 on
  TT10 and 0.37 to 0.69 on TT9, where 0.08 to 0.25 of what it accepts is
  not in stock's. Over the spikes both accept, its amplitude is 0.77 to
  0.88 of stock's at the 1st percentile and 1.10 to 1.50 at the 99th.
- `retire_replay.py` replays rules that stop matching a unit which
  accepts almost nothing on a carry's saved counts, taking the other
  units' fits as unchanged. Retiring a unit after 2 windows under 100
  accepted spikes and matching every unit again every 6 windows leaves
  out 9.7 % of the fits of `t45s45`'s first 36 windows (13 units) and
  0.4 % of `main`'s 96 (3 units), with 0.02 % and 0.001 % of the accepted
  spikes (`results_retire_replay_48h_*.csv`). Fits are not time: in the
  timing above stock selection takes 4.5 to 5.4 ms per returned fit on
  TT3 and 0.5 ms on TT4.
- `retire_units.py` runs a carry with such a rule, and
  `param_sort_variants.py` is `param_sort.py` with gated circus-omp
  registered and `--retire N,K,M`. On the template hybrid
  (`template_hybrid/README.md`, "circus-omp's selection, its floor and
  retirement") gated selection takes 0.44 of stock's matching time, accepts
  4.9 % fewer spikes, finds 0.013 to 0.025 less of eight units and has
  less false on eight; the floor at 4.5 accepts 22 % fewer and finds up
  to 0.124 less. `runs_native_matcher.sh` carries windows 0 to 23 of
  TTM-003-48H with `t45s45`'s seed bank and re-seed sorts, gated, gated
  with retirement, and gated with retirement and the floor at 4.5.
  `compare_native_matcher.py` compares them with `t45s45`'s own carry
  (stock selection) over those windows
  (`results_native_matcher_48h_*.csv`). Gated selection returns 204
  million fits against 403 million and accepts 33.5 million spikes
  against 36.6 million (8.3 % fewer). TT4, TT6, TT8 and TT15 keep 0.96 to
  0.97 of stock's accepted spikes and share 0.85 to 0.93 of them (same
  unit within 1 sample); TT9 keeps 0.50, TT13 0.59 and TT14 0.43, and
  shares 0.17 to 0.23. Its matching took 104 min against 637 min, but
  `t45s45`'s carry ran beside other jobs, so only the fits compare
  cleanly. Retirement leaves out a further 12 % of the fits (179 million)
  and 0.14 % of the accepted spikes, and took 89 min. It retired TT3's
  four units, two of TT13's and one of TT14's from window 2, TT2's unit 3
  in windows 2 to 11, another of TT14's in windows 13 to 17, and 10 of the
  units the re-seed added in window 12 from window 15. The floor at 4.5
  accepts 27 % fewer spikes.
- `circus_gated.py` is the pinned `circus.py` with gated selection, for
  scripts that load a matcher by path. On 20 s of 48H it returns exactly
  the fits of `omp_gated.py`, and with a scalar bound under 0.25 exactly
  stock's. Both copy the `circus.py` pinned until 2026-12-02 (0a15bb81);
  `omp_gated.py` refuses to import on the pin after it, whose circus-omp
  has the same selection as `select_within_bounds=True` (it returns the
  same fits on the 48H check above), and which the carry has used since
  2026-12-03.
- `negated_fits.py` matches 60 s chunks of 48H with both selections on
  the native traces, on the traces negated, and on a phase surrogate (the
  same random phase shift per frequency on the tetrode's four channels,
  which keeps the auto- and cross-spectra and destroys the spikes'
  shapes), and admits the fits with the scores taken on four residuals:
  every returned fit (the carry's), the admitted fits only, and the
  admitted fits with the fits at or over the snr floor by their own size
  (`mf45`) or by their carry snr (`snr45`), each rescored once
  (`results_negated_48h*.csv`, windows 5 and 17 on TT4, TT5, TT9, TT10,
  TT13 and TT14, 720 tetrode-seconds). Both selections return about as
  many fits on the surrogates as on the native traces (stock 605,000
  native, 641,000 negated, 678,000 phase; gated 250,000, 243,000 and
  259,000), template by template. With the carry's residual stock accepts
  34,269 spikes on the native traces and 4,274 on the phase surrogate,
  gated 28,953 and 1,858. With `mf45` they accept 22,270 and 21,888
  native and 603 and 579 on the surrogate (about 0.8 per second per
  tetrode), and gated's accepted spikes are 96 % stock's. On TT9 the
  carry's residual gives stock 1,570 native and 515 phase, gated 457 and
  4. Of the fits on the phase surrogate whose snr is at or over 4.5,
  29 % (stock) and 19 % (gated) have cos_pl at or over 0.5 with the
  carry's residual, and 8 % with `mf45`, where 0.56 is its 99th
  percentile. Admitting on the admitted fits alone until nothing changes
  takes most of the change in the first rescore and then alternates
  between two states 1 to 3 % apart, so the variants rescore once.
  Negated acceptances on TT4, TT5 and TT10 stay above the phase
  surrogate's under every residual, probably fits to negated spikes of
  other units (conjecture); on TT13, which has no live units, they are
  0.74 to 1.13 of the native count under every residual and selection.
  Rerun on 2026-12-03 with masked selection added (`--selections stock
  gated masked`; the stock and gated rows are unchanged): masked returns
  277,000 fits native and 311,000 on the phase surrogate, and accepts
  30,133 and 2,405 with the carry's residual and 21,999 and 591 with
  `mf45`. It keeps gated's rejection on TT9, TT13 and TT14 (TT9 468
  native and 5 phase with the carry's residual, stock 1,570 and 515), so
  what gated drops there is not spikes hidden by unselectable peaks.
- `rescore_admission.py` replays a finished carry's admission on those
  residuals from its saved fits and banks, without matching again, and
  `template_hybrid/runs_rescore.sh` does it for `t45s45_cx` and
  `t45s45_cxg` (`template_hybrid/README.md`, "Admission on other
  residuals").
- `admit_hybrid_gated.py` admits the stored circus-omp output of the
  peel design folder's real-spike hybrid (`hybrid_gated`: 30 cases of
  120 s from TTM-003-48H-2, each tetrode's bank and four foreign units
  injected as template copies, A, as copies each with a real noise
  snippet added, B, or as real spike snippets, C; stock and gated
  selection with the carry's bounds) on three residuals and a grid of snr
  floors 4 to 7 and shape floors 0.3 to 0.6
  (`results_hybrid_gated_admission*.csv`). At the carry's floors, with
  stock selection, found and false per injected spike are 0.842 and
  0.194 on A, 0.716 and 0.213 on B and 0.597 and 0.237 on C with the
  carry's residual, and 0.798 and 0.153, 0.585 and 0.152, and 0.450 and
  0.169 with `mf45`, so `mf45` costs 0.044, 0.131 and 0.147 of found;
  gated selection gives 0.828, 0.662 and 0.541 found with the carry's
  residual and 0.794, 0.576 and 0.441 with `mf45`. B and C carry their
  source's background on top of the host's, and B has most of C's extra
  cost, so that cost comes mostly from the added background, not from
  the spikes' departure from their templates. Taking the best found over
  the grid at or under each false rate, the carry's residual and `mf45`
  cross on A (`mf45` 0.49 against 0.40 at false 0.03 or less, the carry's
  residual up to 0.04 ahead at 0.08 to 0.12), and the carry's residual is
  ahead on B (0.52 against 0.40 at 0.05 or less, level by 0.2) and on C
  by up to 0.03. The two selections are within 0.02 of each other on A
  and C; on B stock is up to 0.05 ahead at false 0.05 or less with the
  carry's residual and within 0.01 with `mf45`.
- `select_within_bounds_generated.py` runs circus-omp with its default
  bounds ([0.6, inf]) on the generated data of the benchmark in
  SpikeInterface PR #4950's discussion (`generate_drifting_recording`
  defaults, 250 units on Neuropixels1-128, static, 100 s, ground-truth
  templates on the channels within 100 µm, 1 s chunks, seeds 0 to 2, every
  spike at its template's size or sizes N(1, 0.1)) and on the same noise
  without the spikes (`results_select_within_bounds_generated.csv`). The
  pin's `select_within_bounds=True` loses 2.0 to 2.7 points of recall and
  0.4 to 2.0 of mean precision against stock on every seed. Its selection
  leaves a template under its threshold out of the selection but not out
  of the peak search: circus-omp takes the best template at each sample,
  keeps the samples whose product is the largest within the vicinity
  (300 samples here, across all channels) and only then applies the
  threshold, so an unselectable peak stays the largest in its window in
  every pass. `omp_masked.py` sets the products of the atoms under the
  threshold to 0 before the peak search, at 0.25 ("unblocked") or at
  max(0.25, the lower bound) ("masked"). With every spike at its
  template's size, unblocked adds 3.1 to 5.7 points of recall and 3.9 to
  6.3 of mean precision on the pin, and 2.5 to 4.9 and 3.8 to 5.0 on
  0.105.4 as released (`omp_release.py`, whose circus-omp equals upstream
  main's at ba38e4d83 apart from one line), most of it on units whose
  template peaks under 5 times the noise (mean recall 0.071 to 0.228 on
  0.105.4; 0.951 to 0.966 on the rest). With sizes varied the mean gains
  are 0.5 to 0.7 points smaller. Masking at the bound adds 0.4 to 0.6
  points of recall to unblocked. On the noise alone, stock returns 1,153
  to 2,199 fits per 100 s, unblocked 1,694 to 5,741 and masked 5,450 to
  17,857,
  all on templates that peak under 5 times the noise. Amplitude errors on
  the spikes all selections find move by under 0.005.
- `omp_blockers.py` records, in 0.105.4's stock run, the peaks left when
  each chunk's loop ends whose best template's estimate is not over 0.25
  (`results_omp_blockers_seed0.txt`, 30 s of seed 0). There are 90 per
  second; their templates' median norm is 2.2 times that of all
  templates, their median estimate 0.14, and 7 % lie within a template
  length of a stock fit of the same template. Of the 2,149 spikes that
  unblocked finds and stock does not, 93 % are outranked at the end of
  stock's loop, at their sample or within the vicinity, by such a
  product, and 99 % have an estimate over 0.25 themselves.
  `omp_blocking_toy.py` checks the reading that a large template's
  projection on noise hides a small unit's spike: circus-omp divides each
  template by its norm before the scalar products, and in the toy (a
  large template on one channel, 8 sd spikes of a small one on another)
  every matcher finds all the small unit's spikes, so the unselectable
  peaks come from signal, not noise.
- `match_hybrid_masked.py` matches `hybrid_gated`'s cases with masked and
  unblocked selection, reproducing its stored stock and gated output
  exactly with the pin, and `admit_hybrid_gated.py --extra` admits them
  (`results_hybrid_masked_admission*.csv`; the stock and gated rows equal
  `results_hybrid_gated_admission.csv`). The selections return 5.57
  (stock), 3.47 (gated), 4.01 (masked) and 6.37 (unblocked) million fits.
  After admission, at equal false rates, unblocked is within 0.013 of
  stock and masked within 0.013 of gated, masked a little ahead on B and
  C at low false rates (0.478 against 0.465 on B at false 0.05 or less
  with the carry's residual).
- `matcher_floor_timing.py --selections gated gated_before stock
  --repeats 3` times masked selection ("gated_before": max(0.25, lower
  bound) checked before picking) against gated and stock on the same
  tetrodes and windows as above, at the carry's floor of 2.5, each
  selection run three times in turn on one core and the median kept
  (`results_check_before_picking_timing_48h.csv`). Over the 18 tetrode
  minutes stock takes 1,429 s, gated 137 s and masked 144 s, so masked
  takes 0.10 of stock's time and 5 % more than gated. On TT4, TT9 and
  TT10 stock takes 480 s and masked 116 s; on TT3, TT13 and TT14, 949 s
  and 28 s. Masked returns 391,000 fits against gated's 345,000 and
  stock's 773,000, and accepts 48,405 spikes against 46,379 and 53,959.
- From fork commit c8d111d22 (pinned 2026-12-04) the pin's
  `select_within_bounds=True` checks before picking, and on 20 s of
  `t45s45`'s window 5 (all tetrodes, the carry's bounds) it returns
  exactly the spikes masked selection returned; with False it returns
  exactly what 05ac652df did. `omp_masked.py` patches only 05ac652df, so
  the scripts above that import it need that pin to run as they did,
  and gated selection checked after picking is no longer in the pin.
- `sortings_carry/t45s45_checkbefore_retire` sorts TTM-003-48H with
  `param_sort.py` at `detect_threshold` and `seed_min_snr` 4.5, the pin's
  check before picking (`gated_selection`) and retirement after 2 windows
  under 100 accepted spikes, matching every unit again every 6 windows.
  Its seed bank and whitening came out identical to `t45s45`'s. Over the
  96 windows it returns 773 million fits against `t45s45`'s 1,642 million
  and accepts 142.8 million spikes against 155.5 million (8.2 % fewer).
  Its matching took 353 min summed over the windows and the carry 12.7 h
  from launch, against 2,718 min and 54 h for `t45s45`, which ran beside
  other jobs. `native_48h.py` puts it beside `main` and `t45s45`
  (`results_native_48h_checkbefore_main_*.csv`,
  `results_native_48h_checkbefore_t45s45_*.csv`). It has 111 sorted units
  against 110 and 60. On the tetrodes with clear units it has 46 units and
  109.9 million spikes, against 44 and 118.9 million in `t45s45` and 39
  and 115.9 million in `main`; against `t45s45` TT6 has 1.00 of the
  spikes, TT4 0.98 and the others 0.84 to 0.94 (TT7 0.84, TT10 and TT11
  0.87). On TT15 it has 9 units and 25.8 million spikes (`t45s45` 9 and
  26.6 million). Over those tetrodes and TT15, 31 of its units are the
  same as one of `t45s45`'s (each holds 0.7 or more of the other's
  spikes), 19 hold 0.5 or more of one of them, and none is new; against
  `main` it is 21, 24 and 3, the same three new units as `t45s45`'s
  (TT12's 47 with 2.1 million spikes, TT8's 2046 with 535 where `t45s45`'s
  2042 has 1,671, the ringing unit on TT15). The re-seed units on TT8 come
  back (2015 and 2016 re-seeded after window 24, 2035 after window 60 as
  `t45s45`'s 2029), as do those on TT5 (2014, and 2042 and 2043 after
  window 72 as `t45s45`'s 2040 and 2041). Two re-seed units are new: TT6's
  2034 after window 60 (0.60 million spikes, 0.63 of them in `t45s45`'s
  21) and TT11's 2044 after window 72 (0.26 million, 0.75 of them in
  `t45s45`'s 40), added at best-shift cosines 0.799 and 0.77 to the
  tetrode's bank, under `reseed_add_cos` 0.8. On TT3, TT13 and TT14 it has
  22 units with 0.61 million spikes (`t45s45` 21 and 1.40 million), and on
  TT1, TT2, TT9 and TT16 34 with 6.41 million (36 and 8.60 million; `main`
  14 and 6.49 million), 8 of them new against `main` (median 0.03 Hz),
  against 19 for `t45s45`. 33 units were retired in some window and 18 at
  the end; the 33 hold 1.68 million spikes. All are on TT1, TT2, TT3, TT9,
  TT13, TT14 and TT16 apart from two on TT8: 2046, and 2015, which
  accepted 78 and 94 spikes in windows 25 and 26 as it grew, sat out
  windows 27 to 29 and came back at the probe in window 30 (`t45s45` has
  103 to 161 of its spikes in each of those windows).
- `native_48h_dropped.py` sorts what each of two runs accepts by what the
  other did at the same time, over the 24 windows with pulses
  (`results_native_48h_checkbefore_t45s45_dropped.csv`). On the tetrodes
  with clear units `t45s45` accepts 29.3 million spikes there and
  `t45s45_checkbefore_retire` 27.1 million. Of `t45s45`'s, 0.779 are
  accepted by the other as the same unit and 0.067 as another unit, 0.006
  were rejected there as refractory, 0.105 sit at a fit the other rejected
  at the snr or relative floor, 0.039 at one rejected for shape, and 0.004
  have no fit. Of `t45s45_checkbefore_retire`'s the shares are 0.848,
  0.059, 0.009, 0.074, 0.009 and under 0.001. The spikes only one run
  accepts (floor, shape or no fit) are small: snr 5.17 and 5.24 against
  6.84 and 6.83 for those both accept as the same unit, amplitude 0.88 and
  0.86 against 1.03 and 0.99, cos_pl 0.55 against 0.65 (means of the
  units' medians, weighted by spikes). Units whose shared spikes fall
  silent during the pulse (0.02 or less of the outside rate: TT6's 18 to
  20, TT8's six units, TT12's 43, 44, 46 and 47) stay at 0.00 to 0.05 in
  the spikes either run accepts alone. Elsewhere the two differ: at onset
  TT4's 12 has 30.7 on shared spikes and 11.8 and 6.0 on those `t45s45`
  and the other run accept alone, TT10's 35 10.8 against 3.0 and 6.2,
  while TT4's 8 has 0.60 against 7.2 and 7.5 (2,083 and 2,424 spikes), and
  units on TT5, TT7 and TT11 at 0.03 to 0.05 during the pulse are at 0.11
  to 0.41. So the spikes either selection accepts alone are probably part
  the unit's own and part fits to its neighbours' spikes (conjecture); on
  this test the two runs' sets look alike, so it does not say which is
  cleaner.
- `reseed_template_cosines.py` and `reseed_one_or_two_blend.py` take a
  run, its cases and output places as optional arguments, and on
  2026-12-07 ran on TTM-003-48H's new `main` for the two re-seed units it
  adds over `t45s45` (`results_reseed_one_or_two_blend_main.csv`). TT6's
  2034 has template cosine 0.80 to 21 unwhitened and 0.76 whitened (0.80
  between the bank templates, just under `reseed_add_cos`), and 0.10 to
  0.38 whitened to TT6's other units; TT11's 2044 has 0.81 and 0.71 to 40,
  and 0.29 to 0.65 whitened to the others, though 0.84 and 0.85 unwhitened
  to 38 and 39. The pair events' second spike's energy has a median of
  0.68 for 21 and 2034 and 0.34 for 40 and 2044, against 0.57 and 0.32 for
  the added spikes and 0.12 to 0.15 and 0.06 to 0.08 for the burst spikes,
  with two-spike amplitudes of 0.99 to 1.06 and a mixture weight of 1.00
  on the added spikes for both. So their near-coincident events hold two
  spikes as well, like those of the TT8 and TT5 pairs.
- TTM-003-SD1 sorted with the defaults of 2026-12-07 (`ttm-sort all
  --no-pulse-relax` on `main`'s binary, in
  `sortings_carry/t45s45_checkbefore_retire`) took 70 min to the export
  and the analyzer stage 13 min more. Its seed kept 65 of 65 units and
  merged them to 54; with 11 windows it has no re-seed. Against SD1's
  `main` (`results_native_sd1_checkbefore_main_*.csv`) it has 54 units and
  12.60 million spikes against 39 and 11.12 million. On the tetrodes with
  clear units it has 30 units and 7.92 million spikes against 29 and 7.74
  million; 19 are the same as one of `main`'s, 8 hold 0.5 or more of one,
  and one is new (TT5's 16, 51,558 spikes, snr 4.5, ISI violation ratio
  0.002), while every unit of `main` there has 0.62 or more of its spikes
  in the new run. On TT2 it has 5 units and 1.10 million spikes against 1
  and 0.24 million: three of them (470,392, 389,928 and 226,531 spikes,
  isolation distance 53 to 87, ISI violation ratio 0.001 to 0.034) hold
  0.03 to 0.30 of their spikes in `main`, whose one unit there has 0.59 of
  its spikes in the largest. Units 4, 5 and 6 there lock to the 100 Hz
  cycle of the sample clock and to the 20.07 Hz bursts (next entry; 0.93,
  0.96 and 0.61 to the cycle, 0.51, 0.27 and 0.42 to the bursts, against
  0.06 at 21.3 Hz), as does `main`'s one TT2 unit (0.81 and 0.32). TT2's
  other two new units, 2 and 3 (4,023 and 4,589 spikes), lock to neither
  (0.09 and 0.11 to the cycle, 0.19 and 0.20 to the bursts, against 0.21
  and 0.18 at 21.3 Hz). Conjecture: of TT2's added units only 2 and 3 can
  be cells. On TT15 it has 6 units and 2.59 million spikes against 2 and
  2.15 million, on TT3, TT13 and TT14 8 with 49,000 against 2 with 24,000
  (TT3's four hold 30 to 10,976 spikes), and on TT1, TT9 and TT16 5 units
  as `main` has, 3 the same as one of `main`'s and 2 holding 0.5 or more
  of one. It retired TT3's 7, 9 and 10 and TT14's 45 from window 2.
- `periodic_units.py` measures how each unit's spikes lock to two signals
  in TTM-003's recordings: the 100 Hz cycle on the sample clock that
  TT15's units follow (`docs/reports/2026-10-26_ttm003_bad_periods.md`,
  section 7), taken as the frame mod 300, and the bursts of about 2.5 ms
  at 7.7 to 7.8 kHz on all tetrodes at 20.07 Hz, which are not locked to
  the clock (`docs/plans/2026-11-22_tetrode_pipeline_reevaluation.md`,
  first results). In each 300 s block with 50 spikes or more (at most 1000
  drawn) it takes the resultant length at 100 Hz, the best over 20.040 to
  20.090 Hz (the bursts run from 20.04 to 20.07 Hz over TTM-003-48H and
  from 20.06 to 20.08 Hz over 48H-2) and the best over 21.275 to 21.325 Hz
  as a control, and reports the median of each over blocks
  (`results_periodic_units.csv`: 48H's `main` and `main_t55s50`, 48H-2's
  `main`, SD1's `main` and `main_t55s50`). On the clear tetrodes every
  unit of these sorts is at 0.036 or less to the cycle and, but for one
  unit, at 0.074 or less to the bursts, against 0.075 or less at 21.3 Hz.
  The exception is TT4's unit 9 in 48H's `main` (2,666,691 spikes, 0.93 to
  the bursts, 0.03 to the cycle), the same unit as `main_t55s50`'s 5 and
  as 48H-2's `main`'s 5 (2,660,568 spikes, 0.94). Of its intervals 0.76
  lie within 48.3 to 51.7 ms, its autocorrelogram is empty below 49 ms,
  its snr is 3.8 and its template is ragged, and the cross-correlograms of
  TT4's other four units in 48H's `main` with it are 0.80 to 0.88 as high
  within 1.5 ms as at 20 to 40 ms. SD1's TT4 units are at 0.06 to the
  bursts. Units at 0.6 or more to the cycle are on TT1, TT2 and TT15 only,
  in every sort: 12 of the 31 units on those tetrodes in 48H's `main` (4
  on TT1, 2 on TT2, 6 on TT15; 26.85 million spikes, 0.19 of the sort's),
  5 of 14 in its `main_t55s50` (25.48 million, 0.17), 11 of 17 in 48H-2's
  `main` (35.39 million, 0.26), 9 of 13 in SD1's `main` (4.04 million,
  0.32) and 4 of 5 in SD1's `main_t55s50` (2.76 million, 0.25). To the
  bursts they are at 0.08 to 0.52, with 0.13 or less at 21.3 Hz. Seven
  units, all on TT2, are at 0.41 to 0.56 to the cycle (48H's `main` 2031
  and 2032, its `main_t55s50`'s 3, 2012 and 2013, 48H-2's `main`'s 2008
  and 2009), with 0.13 to 0.28 at 21.3 Hz, where fewer spikes per block
  raise the control. Nothing in the carry or the analyzer marks any of
  these units: they are in each run's `sorting` and in the viz bundles of
  all three recordings. `native_units_figure.py` draws chosen units of one
  session's runs side by side (template, autocorrelogram, amplitude over
  time, cross-correlograms); `--renamed main=t45s45_checkbefore_retire`
  reads 48H's renamed `main` from
  `results_native_48h_checkbefore_main_units.csv`. Since 2026-12-07 the
  analyzer stage flags units at 0.6 or more (`ttm.periodic`, from the
  manifest's `periodicSignals`, with a control at 1.061 times the
  frequencies); `ttm-sort periodic` flagged 13 units of 48H's `main` and 9
  of SD1's, those above.
- TTM-003-48H-2 sorted with the defaults of 2026-12-07 (`ttm-sort all
  --pulses ... --no-pulse-relax` on `main`'s binary, in
  `sortings_carry/t45s45_checkbefore_retire`). Its seed kept 76 of 77
  units and merged them to 63, against `main`'s 40, and its re-seeds added
  36 units against 15. Over the 96 windows it returns 642 million fits
  against `main`'s 783 million and accepts 134.3 million spikes against
  137.2 million (2.1 % fewer). Its matching took 308 min summed over the
  windows against 560 min, and the carry 12.9 h from launch beside the
  periodic-signals sorts. `native_48h.py` puts it beside `main`
  (`results_native_48h2_checkbefore_main_*.csv`). It has 99 sorted units
  against 55 and 4.77 million multi-unit events against 7.67 million. On
  the tetrodes with clear units (TT4 to TT8, TT10 to TT12) it has 40 units
  and 88.6 million spikes against 34 and 93.5 million, 0.91 (TT7, TT8) to
  0.99 (TT5) of `main`'s per tetrode. 15 of its units there are the same
  as one of `main`'s, 19 hold 0.5 or more of one, and none is new, while
  every unit of `main` there has 0.63 or more of its spikes in the new run
  (TT6's 2004 0.63, TT5's 2010 0.67, the others 0.74 or more). The extra
  units are splits of `main`'s. TT4's burst unit 5 is the new run's 12 and
  13 (1.68 and 1.18 million spikes, 0.94 and 0.93 to the bursts, with 0.82
  and 0.95 of their spikes in 5). TT6's 11 and 2004 are 20 to 23 and 2029
  (2029 re-seeded after window 72), with templates at cosine 0.87 to 0.97
  to 11's and ISI violation ratios 0.004 to 0.025; the cross-correlograms
  of these five pairwise are 0.65 to 1.17 of their level at 10 to 20 ms in
  the 1 ms bin at zero lag, so none of them is empty there as one cell's
  autocorrelogram is. TT5 and TT7 each have one unit more, whose best
  match is the same unit of `main` as another's (7 for 15 and 19, 12 for
  24 and 25), and TT12 has 7 units against 6. On TT9 it has `main`'s three
  units, 2024 for 2007 (0.91 of 2024's spikes in 2007). On TT15 it has 14
  units and 27.9 million spikes against 8 and 26.7 million, on TT1, TT2
  and TT16 23 units and 10.2 million spikes against 10 and 9.6 million (12
  of them new, TT1's 2010 and 2021 with 76 and 164 spikes), and on TT3,
  TT13 and TT14, where `main` has none, 19 units with 0.58 million spikes.
  30 units were retired in some window and 19 at the end; the 30 hold 0.92
  million spikes, all on TT1, TT2, TT3, TT13, TT14, TT15 (2027 and 2035)
  and TT16. `ttm-sort periodic` flags 21 of its sorted units (TT1 1, TT2
  6, TT4 2, TT15 12; 39.9 million spikes, 0.30 of the sort's), where
  `main` has 12 at 0.6 or more in `results_periodic_units.csv` (38.1
  million, 0.28), and TT15's multi-unit unit (0.64 to the cycle). One
  flagged unit is new: TT2's 5 (1.42 million spikes, snr 5.8, isolation
  distance 61, 0.66 to the cycle and 0.42 to the bursts) has 0.15 of its
  spikes in `main`.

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
at half size with the shape unchanged. What the real driven cells do was
measured on the carry's own fits, with the limits below. The session that
developed peel reviewed the method, reading the scripts and tables
without rerunning them, and the controls it asked for are included.

`pulse_shapes.py` takes each unit the carry called a sustained responder
in any window and its fits in every pulse window. The matcher fits these
units far more often than they spike (TT4's unit 7 has 98,109 fits inside
pulses, 79,678 events once fits within 1.5 ms of each other are joined,
and 61,512 events with a negative peak of 4 noise sd within 10 samples),
so an event is a fit of the unit, of any admission reason, with such a
peak. That says something spiked, not that the unit did. Each event's
snippet is the whitened traces less the other units' accepted fits; the
reference is the unit's mean accepted lead spike outside pulses in the
same window. The same measures are taken for events of the same definition
outside the pulses, and for synthetic events (each real event's scale
times the reference, plus a stretch of the same traces at a random time of
the same kind, inside pulses for in-pulse sets, with no fit of the unit
within 1.5 ms). Those backgrounds hold more of the unit's own neighbouring
spikes 1.5 to 3 ms away than real events do, since a real event's
neighbours keep a refractory gap, so their mean is not zero at the event
and the synthetic control is conservative. Recomputed from the rebuilt
residual, the carry's snr of these fits comes out exactly as saved
(`results_pulse_shapes_48h_check.csv`). Figures are in
`/Volumes/scratch/gfindlay/ttm_pipeline_reeval/pulse_shapes/`.

Eight units fire many events inside the pulses: 7 and 2004 on TT4, 16 on
TT6, 26 and 28 on TT10, 29 and 30 on TT11, and 2005 on TT5. Whether a
unit's in-pulse events are one cell's comes from their pairs within a
pulse against pairs between consecutive pulses of the same train
(`results_pulse_shapes_48h_intervals.csv`), with events joined without
chaining (the largest fit first, every fit within 1.5 ms of it joined), so
that a surplus fit between two spikes cannot merge them. From 15 ms after
onset, at 1.5 to 2 ms, the ratio is 0.07 for unit 7, 0.01 for unit 16,
0.28 for unit 29, 0.36 for unit 26, and 0.46 to 0.85 for units 2005, 30,
2004 and 28. Unit 7's curve dips at 1.5 to 3 ms, peaks at 3 to 4 ms (2.00)
and dips after it, as one regular fast cell does and a sum of cells does
not, and it does so in each time bin from 15 ms on (from 15 to 50 ms,
where it fires fastest, the peak is at 2 to 3 ms); unit 16's dip is near
complete in every bin. Unit 29 dips (0.16 to 0.37 by time bin) and peaks
after it (1.20 to 1.91). If the events that are not the cell's were
independent of it, a ratio r at 1.5 to 2 ms would mean a share p of them
with r between 2p(1 - p) and 1 - (1 - p)^2, at most about 4 % for unit 7
and 15 to 17 % for unit 29; that is an assumption, not a measurement, and
a cell that fires a few spikes 1.5 to 2 ms apart makes it an upper bound.
Unit 26 dips (0.32 to 0.45) with no peak after it. Events of the in-pulse
definition in the control spans have more pairs than the shift predictor
at every lag (1.5 to 4.8 times). The four other units the carry called
sustained in 2 or 3 windows (0, 1, 43 and 44) have ratios above 1 inside
pulses and 3 to 6 events with a peak per second there; they are left out.

From 100 ms after onset to the offset (`results_pulse_shapes_48h_shape.csv`,
sets `in`, bin `100 ms-offset`, and `out_any`):

| Unit | Tetrode | Events | Pairs at 1.5 to 2 ms | Cosine (synthetic) | Cosine outside, same definition | Troughs, largest wire first | Troughs outside, same definition | Width at half depth, ms (outside) | Energy added (synthetic) |
|---|---|---|---|---|---|---|---|---|---|
| 7 | TT4 | 26,426 | 0.07 | 0.954 (0.982) | 0.997 | 0.71, 0.69, 0.51, 0.55 | 0.75, 0.74, 0.74, 0.74 | 0.22 (0.20) | 17.6 (10.6) of 203 |
| 16 | TT6 | 3,316 | 0.01 | 0.961 (0.992) | 0.999 | 0.59, 0.44, 0.44, 0.55 | 0.84, 0.82, 0.82, 0.81 | 0.27 (0.27) | 11.0 (3.1) of 138 |
| 26 | TT10 | 7,655 | 0.36 | 0.928 (0.998) | 0.997 | 0.67, 0.68, 0.63, 0.65 | 0.77, 0.74, 0.76, 0.78 | 0.27 (0.20) | 26.1 (0.4) of 146 |
| 29 | TT11 | 9,620 | 0.28 | 0.962 (0.998) | 0.996 | 0.72, 0.77, 0.55, 0.71 | 0.77, 0.74, 0.85, 0.79 | 0.25 (0.24) | 14.6 (1.0) of 188 |
| 2005 | TT5 | 1,817 | 0.46 | 0.976 (0.998) | 0.998 | 0.63, 0.50, 0.58, 0.58 | 0.75, 0.75, 0.75, 0.78 | 0.26 (0.22) | 6.1 (0.1) of 125 |
| 28 | TT10 | 7,120 | 0.85 | 0.995 (1.000) | 0.999 | 0.80, 0.77, 0.76, 0.74 | 0.82, 0.80, 0.81, 0.82 | 0.13 (0.14) | 1.1 (-0.1) of 161 |
| 30 | TT11 | 4,218 | 0.68 | 0.962 (0.999) | 0.997 | 0.68, 0.88, 0.67, 1.11 | 0.77, 0.79, 0.78, 0.88 | 0.27 (0.26) | 12.9 (0.2) of 138 |
| 2004 | TT4 | 1,781 | 0.81 | 0.969 (0.998) | 0.998 | 0.63, 0.59, 0.57, 0.53 | 0.78, 0.80, 0.77, 0.76 | 0.30 (0.25) | 8.3 (-0.1) of 139 |

Pairs are the ratio above, from 15 ms after onset. Cosine is between the
events' mean and the reference. Troughs are the
events' mean over the reference on each wire, in the recording's units.
Energy added is what a template of the events' mean explains in an event
beyond the scaled reference, in noise variance, cross-validated over odd
and even pulses, out of what the scaled reference explains.

- Units 7 and 16, whose in-pulse events have a clean refractory period,
  change shape inside the pulses: unequal shrinking across wires (unit
  7's third wire to 0.51 while its first is at 0.71), cosine 0.954 and
  0.961 where synthetic events on in-pulse backgrounds reach 0.982 and
  0.992. Events of the same definition outside the pulses keep the
  reference's shape (cosine 0.997 and 0.999) and shrink evenly across
  wires. The cosine is the same for events with no other 4 sd peak within
  90 samples, for those with no accepted fit of another unit there, and
  for those with no other event of the unit there, and the highest
  cosine in any window is 0.967 and 0.965
  (`results_pulse_shapes_48h_windows.csv`).
- Unit 29's events, mostly one cell's by their intervals, shrink
  unequally across wires in the same way. Unit 26's events broaden (width
  at half depth 0.27 against 0.20 ms), but whether they are one cell's is
  open: their dip has no peak after it, and 37 to 50 % of them are made of
  more than one fit. For units 2005, 30, 2004 and 28 the events may be
  several cells', so a shape change cannot be given to the unit; unit 28's
  events keep the reference's shape from 50 ms after onset.
- Net of the synthetic events' level, the energy a template of the
  events' mean adds is about 7 of 203 for unit 7 and 8 of 138 for unit 16:
  a real but small change of shape. In the peel results below, what an
  in-pulse template buys is mostly its size and its lower cost, not its
  shape.
- Size: events of the same definition outside the pulses are about as
  small as those inside (scale 0.67 to 0.78 against 0.58 to 0.81; smaller
  inside by more than 0.05 only for units 16, 2004 and 30), so the size of
  in-pulse events against the accepted spikes cannot be attributed to the
  pulse. Those outside events are not shown to be one cell's, so the
  control does not show the size comes from the definition either. From
  15 ms after onset, where the intervals show one cell in each time bin,
  unit 7's events go from 0.80 of the reference (15 to 50 ms) to 0.72 (50
  to 100 ms) and 0.70 (100 ms to offset).
- Burst-tail spikes outside pulses, under 3 ms after the spike before,
  keep their shape and size (cosine 0.979 to 0.999, scale 0.96 to 1.01).
- Along the direction in which the events' mean differs from the
  reference, events spread within 10 % of synthetic events of their
  mean's shape on in-pulse backgrounds for units 7, 16, 29, 30 and 2005
  (0.18 to 0.22 against 0.17 to 0.22), and more for units 26 and 2004
  (0.25 and 0.26 against 0.18 and 0.21).
- The first event of each pulse has cosine 0.82 to 0.89 with the reference
  for units 7, 26, 29 and 2004, and trough to peak 1.15 to 1.28 ms
  against 0.33 to 0.70 ms. Conjecture: several cells answer the onset at
  once, or the light adds an artefact.
- Negative peaks of 4 noise sd with no fit of any unit within 10 samples
  come at 2.0 to 3.3 per second inside pulses and 1.8 to 3.4 in control
  spans of the same length from 500 ms after onset
  (`results_pulse_shapes_48h_detect.csv`), so the event lists miss no
  large population inside the pulses.

`peel_pulses.py` runs `peelmatch` (992cfd9, template ends ramped over 8
samples, noise fit on 60 pieces of 1 s spread over each window) on the
pulse trains of the five tetrodes. On TT4 in window 24 the block gives
the same 4,806 fits, units and sizes as peel on the whole window, away
from the block's ends (`--check-block`). How many of peel's fits inside
the pulses are false cannot be told on this recording; the measures below
are agreement with the event lists above, which are circus-omp's fits,
and the cost side as far as it can be bounded.

The share of the eight units' events from 15 ms after onset to the
offset with a fit of the same unit within 10 samples, and in brackets the
share of random in-pulse times with one
(`results_peel_pulses_48h_events.csv`):

| Unit | circus-omp, accepted | peel | In-pulse template | Its in-pulse rate | Its theta offset 10 | Its theta offset 0 |
|---|---|---|---|---|---|---|
| 7 | 0.816 (0.132) | 0.486 (0.072) | 0.685 (0.103) | 0.832 (0.133) | 0.957 (0.169) | 0.993 (0.201) |
| 16 | 0.619 (0.015) | 0.054 (0.001) | 0.148 (0.003) | 0.240 (0.005) | 0.646 (0.014) | 0.957 (0.033) |
| 26 | 0.441 (0.025) | 0.204 (0.011) | 0.413 (0.023) | 0.542 (0.032) | 0.760 (0.057) | 0.902 (0.093) |
| 29 | 0.726 (0.060) | 0.463 (0.027) | 0.555 (0.036) | 0.666 (0.048) | 0.820 (0.075) | 0.905 (0.114) |
| 2005 | 0.354 (0.008) | 0.126 (0.002) | 0.203 (0.004) | 0.272 (0.006) | 0.587 (0.018) | 0.878 (0.052) |
| 28 | 0.575 (0.020) | 0.578 (0.021) | 0.622 (0.023) | 0.661 (0.025) | 0.711 (0.028) | 0.788 (0.034) |
| 30 | 0.326 (0.011) | 0.171 (0.005) | 0.198 (0.007) | 0.209 (0.008) | 0.376 (0.022) | 0.537 (0.057) |
| 2004 | 0.290 (0.010) | 0.194 (0.005) | 0.240 (0.007) | 0.285 (0.010) | 0.529 (0.027) | 0.775 (0.067) |

The in-pulse template is the unit's mean event inside pulses from 15 ms
after onset over the other pulse windows, matched with the bank from onset
to 5 ms after offset. Each column to its right changes one more of that
template's priors: its expected rate set to the unit's rate of events
with a peak inside pulses (28 to 207 Hz, over all windows including the
one matched) instead of 5 Hz, then its theta offset lowered from 20; the
bank keeps peel's defaults. circus-omp's accepted fits have the pulse rule
only in the windows where the carry called the unit a sustained
responder.

- Peel's obstacle in the pulses is its cost per spike more than its
  amplitude floor. In peel's units the templates of the six driven units
  in window 24's bank have energy 41 to 73; a spike enters when the drop
  it brings exceeds its cost, about 38 at 5 Hz and theta offset 20. A
  spike at 0.7 of unit 7's template gains about 28 at its best amplitude;
  with the noise on that gain it is taken about a quarter of the time.
  The break-even size for unit 7 is 0.78 at theta offset 20 and 0.70 at
  10. An in-pulse template of the right shape has energy 24 to 51, under
  the cost for units 16, 26, 29 and 30. The rate term is the expected
  rate's prior; theta offset 20 was set on real data to hold false fits
  down, and nothing here measures what 10 costs inside the pulses.
- With a lower cost the in-pulse template takes its unit's full-size
  spikes inside the pulses too: at theta offset 10 the bank template keeps
  0.0 to 1.3 of a unit's fits per second there, so inside the pulses the
  unit is its in-pulse template.
- Left to run outside the pulses, at theta offset 10 the in-pulse
  templates add 4.2 to 18.7 fits per second in the control spans that no
  fit of the unit with the bank alone explains
  (`results_peel_pulses_48h_rates.csv`).
  Inside the pulses they add 140 per second for unit 7 and 70 for unit
  29, 13 to 27 times their rate in the control spans, but 19 per second
  for unit 16 (1.8 times) and 9.5 for unit 28 (less than in the control
  spans). The noise fit is the window's average; inside the pulses the
  background is busier, so false fits there are probably above what the
  control spans show.
- At theta offset 10, 17 to 50 % of the other units' in-pulse fits with
  the bank alone get an in-pulse template fit within 10 samples instead,
  either spikes of the driven cell they had taken or spikes of their own
  the in-pulse template takes.
- Of peel's fits inside pulses, 0.64 to 0.89 per tetrode have a 4 sd peak
  within 10 samples at theta offset 10, against 0.66 to 0.91 for
  circus-omp's accepted fits and 0.85 to 0.98 for peel with the bank
  alone (`results_peel_pulses_48h_peaks.csv`).
- Choosing the in-pulse templates' priors needs ground truth with in-pulse
  spikes of the real shapes and sizes, and the in-pulse template is only
  a cell's where its events are one cell's.

### An in-pulse hybrid

`pulse_hybrid.py` plants the spikes of units 7 (TT4) and 16 (TT6), whose
in-pulse events are one cell's, on other tetrodes in the same pulse
windows, so the plants keep the cells' timing against the light and sit
in real in-pulse background. Truth is each donor's events joined without
chaining with a 4 sd peak (inside pulses any admission reason, outside
only accepted ones), at most about 4 % of unit 7's in-pulse events not
the cell's. Plants are in units of each tetrode's noise sd per wire, on a
support of -50 to +100 samples whose ends outside the template's -30 to
+60 are ramps: "sized", each event's scale times a mean shape of that
window's events (its time bin inside pulses when the bin has 300 events
or more, else a pooled in-pulse mean; for unit 16 most windows fall back,
`results_pulse_hybrid_48h_shapes.csv`); "shrunk", the same with each
scale moved toward its group's mean so that the scales' spread loses its
noise part (below); "real", the donor's traces less
its other units' accepted fits over the events' windows, which brings
their surroundings; and "none", nothing planted, where every fit of the
donor's templates is false. Each tetrode is matched with its bank plus
the donor's reference from the other pulse windows; the variants add,
inside the pulses, an in-pulse template from the other windows for the
donor and for each of the tetrode's driven units, at each unit's
in-pulse rate and theta offsets 20 to 0. The donor is also matched on its
own tetrode with the same templates ("native"). Hosts are TT9 (4
accepted fits per second inside pulses in window 24), TT10, TT11 and TT4
(72 to 216); TT15 has three wires and is left out. Planted events are
matched one to one (closest first) by a fit of the donor within 10
samples. The noise fit is the window's average, inside and outside
pulses, except in the variants that fit it inside the pulses (below).

Inside the pulses from 15 ms after onset, the share of planted events
found (sized plants; native: the donor's own events) and the donor's
false fits per second with nothing planted
(`results_pulse_hybrid_48h_scores.csv`):

| Donor, in-pulse rate | Tetrode | Bank | In-pulse rate, theta offset 20 | 15 | 10 | 5 | 0 | 10, no host in-pulse templates |
|---|---|---|---|---|---|---|---|---|
| 7, 207 Hz | native | 0.51 | 0.83 | 0.91 | 0.95 | 0.98 | 0.99 | 0.96 |
| 7 | TT9 | 0.65, 0.02 | 0.83, 0.07 | 0.88, 0.25 | 0.91, 0.68 | 0.94, 1.7 | 0.96, 4.1 | 0.91, 0.68 |
| 7 | TT10 | 0.51, 0.39 | 0.73, 0.51 | 0.80, 0.98 | 0.86, 2.1 | 0.91, 4.4 | 0.94, 9.7 | 0.86, 4.5 |
| 7 | TT11 | 0.43, 1.1 | 0.67, 2.2 | 0.74, 3.9 | 0.81, 7.3 | 0.86, 13 | 0.91, 22 | 0.82, 19 |
| 16, 32 Hz | native | 0.06 | 0.24 | 0.42 | 0.65 | 0.84 | 0.96 | 0.65 |
| 16 | TT9 | 0.33, 0.03 | 0.59, 0.06 | 0.69, 0.19 | 0.77, 0.55 | 0.85, 1.6 | 0.91, 4.8 | 0.77, 0.55 |
| 16 | TT11 | 0.15, 0.17 | 0.27, 0.21 | 0.39, 0.62 | 0.52, 2.0 | 0.65, 5.6 | 0.77, 15 | 0.52, 2.3 |
| 16 | TT4 | 0.15, 2.5 | 0.23, 1.8 | 0.33, 2.6 | 0.45, 4.0 | 0.59, 6.7 | 0.71, 13 | 0.47, 36 |

The hosts' own driven units, whose in-pulse templates the variants add,
fit this many times per second there with nothing planted
(`results_pulse_hybrid_48h_host.csv`); none of these fits can be scored:

| Host | Bank | In-pulse rate, theta offset 20 | 15 | 10 | 5 | 0 |
|---|---|---|---|---|---|---|
| TT10 (units 26, 28) | 46 | 82 | 100 | 122 | 149 | 188 |
| TT11 (units 29, 30) | 46 | 80 | 106 | 140 | 185 | 246 |
| TT4 (units 7, 2004) | 104 | 198 | 232 | 266 | 303 | 349 |

- What the hybrid shows is the direction and rough size of the trade
  for a fast cell: for unit 7 each step down in theta offset buys found
  at a donor false rate that rises faster on busier hosts (at theta
  offset 10, 0.4 to 4.5 % of the rate of found spikes, 202 planted per
  second). It does not give an operating point.
- A lowered-cost in-pulse template must not be added for one unit alone:
  without the host's own in-pulse templates, the donor's takes their
  in-pulse spikes (unit 16 on TT4: 36 false fits per second against 4.0).
  With them, the donor's false rate is what is left after the hosts'
  templates have absorbed the background, and the hosts' templates add
  76 to 162 fits per second at theta offset 10. Those match the rates of
  the hosts' event lists inside pulses (pulse_shapes.py: 133, 121 and 247
  per second), but for units 26, 28, 30 and 2004 those lists may be
  several cells', so how many of the added fits are true is not known.
- The donor's template on a host is another tetrode's shape, with no
  neighbour like it; a unit's in-pulse template among neighbours of
  similar shape probably makes more false fits, so the rates with
  nothing planted are a floor for a real unit, not an estimate.
- For unit 7 the hybrid is about as hard as the native problem (found
  with the bank 0.43 to 0.65 against 0.51 native). For unit 16 it is
  easier at the low end: 0.15 to 0.33 against 0.06 native with the bank,
  while at theta offset 10 native (0.65) falls within the hosts' range.
  The template is not the cause (native with the carried bank template
  gives 0.054, with the reference used here 0.06), nor are neighbours (on
  its own tetrode 95 % of unit 16's in-pulse events get no fit at all and
  none goes to another unit, `results_peel_pulses_48h_events.csv`). Under
  TT10, TT11 and TT4's noise fits the donors' templates have energy within
  9 % of their own tetrode's (`results_pulse_hybrid_48h_energy.csv`),
  under TT9's 28 to 38 % more, so TT9 is the easiest host.
- Two things widen the spread of a planted spike's evidence, which raises
  found for a cell found well under half the time and lowers it for one
  found most of the time: a planted scale already holds the donor
  tetrode's noise, and the host's in-pulse background may be busier than
  the donor's. Sized plants whose scales have the noise variance taken out
  ("shrunk": the noise variance of a scale, from background stretches of
  the same traces, is 0.015 to 0.024 against scale variances of 0.024 to
  0.083 inside pulses, so each scale moves toward its group's mean by a
  factor of 0 to 0.83; `results_pulse_hybrid_48h_shapes.csv`) move unit 7
  at theta offset 10 toward its native share (0.87 to 0.97 against 0.81
  to 0.91 sized and 0.95 native) but leave unit 16 with the bank where it
  was (0.14 on TT11 and TT4 against 0.15 sized and 0.06 native).
- Peel's own size of each event (`pulse_hybrid.py --sizes-only`: the
  donor's reference placed at the event and refitted with a flat
  amplitude prior and no floor, as evidence over energy;
  `results_pulse_hybrid_48h_sizes.csv`) shows where the planted events
  differ. For unit 16 from 15 ms after onset the mean is 0.573 natively
  and 0.59 to 0.61 planted, but the spread is 0.104 natively against 0.14
  to 0.27 planted, shrunk or not (the shrink takes little of it, 0.211 to
  0.194 on TT11), and the share at 0.75 or more is 0.05 natively against
  0.13 to 0.27 planted, which rises with found with the bank (0.06 against
  0.14 to 0.15 on TT11 and TT4; on TT9, where the higher energy lowers the
  bar, the share at 0.65 or more is 0.33 to 0.36 and found 0.33 to 0.35).
  Natively the spread is under what noise alone would give in peel's
  units (1 over the root of the energy, 0.115), and unit 16's reference on
  random in-pulse stretches has variance 0.019 on its own tetrode, whose
  other units fall silent in pulses, against 0.030 on TT11 and 0.047 on
  TT4 (`pulse_background.py`, `results_pulse_background_48h.csv`).
  Conjecture: peel's noise fit is the window's average, its own tetrode is
  quieter than that inside the pulses and the busy hosts louder, so the
  planted events' evidence spreads more, and for a cell under the bar
  that raises found. For unit 7 the means agree within 0.03 (0.765
  natively) and the planted spread is again larger (0.19 to 0.29 against
  0.185).
- For a cell near the bar, then, found in the hybrid is not found on the
  cell's own tetrode, by an amount the hybrid cannot give without a native
  arm.
- With lower theta offsets unit 7 gets a second fit on a planted spike
  more often (duplicates 4.3 to 5.2 per second at theta offset 10, sized);
  unit 16 almost never.
- Real and sized plants give found within 0.04 of each other. That does
  not show the sized copies are fair: real windows add the donor's
  background to the host's, which should lower found, and import spikes
  near planted events, which should raise it. Real plants bring more false
  fits on a quiet host (unit 7 on TT9 at theta offset 10: 22 per second
  against 1.2 sized and 0.68 with nothing planted), which is why false
  fits are read from the runs with nothing planted.
- Found against random in-pulse times stays above chance (unit 7: chance
  0.12 to 0.13 at theta offset 10; unit 16: 0.01 to 0.02).

Further variants fit the noise inside the pulses (one piece of 4,096
samples per pulse from 15 ms after onset, about 8 s a window) and use that
fit for the second matching, at the in-pulse rate and theta offsets 20 to
5. With peelmatch's default estimator the fit fails on 3 of the 120
tetrode-windows (`noise_fit_census.py` above); those are listed in
`results_pulse_hybrid_48h_degenerate.csv` and left out of both fits in
`results_pulse_hybrid_48h_scores_common.csv`. With Burg's method for every
fit, window and in-pulse (`--ar-method burg`,
`results_pulse_hybrid_48h_burg_*.csv`), none fails. Read at equal false
rates, with the theta offset swept under each fit (sized plants, from 15
ms after onset):

- The in-pulse fit does not find more. Under Burg, found at the in-pulse
  fit's false rates is within 0.012 of the window fit's for unit 7 on
  TT9, TT10 and TT11 and for unit 16 on TT9; for unit 16 it is 0.055 to
  0.070 lower on TT11 and 0.023 lower on TT4 (the one rate where the two
  curves overlap there). The default estimator, its failed fits left out,
  gives the same (-0.074 to +0.028).
- What it changes is the noise's spectrum more than its level. A wire's
  level under it is 0.90 to 1.05 of the window fit's (Burg), but a
  template's energy under it is a median 0.68 to 1.30 of its energy under
  the window fit: on TT4, 52 against 76 for unit 7's reference and 51
  against 69 for unit 16's; on TT11, 58 against 74 and 63 against 69; on
  TT6, 97 against 75 for unit 16's; on TT9 and TT10 within 6 %
  (`results_pulse_hybrid_48h_burg_energy.csv`). Both estimators give the
  same medians. On the hosts that acts as a change of theta offset along
  nearly the same curve. Conjecture: on TT4 the quiet windows inside the
  pulses hold small spikes and tails of unit 7's train, which puts power
  in the templates' band.
- On the donors' own tetrodes, where no false rate can be read, found at
  each theta offset is lower under the in-pulse fit: at theta offset 10,
  0.84 against 0.96 for unit 7 and 0.41 against 0.66 for unit 16 (Burg),
  though unit 16's template energy rises there; why is not established.
  The one-window first look (window 24, unit 16 up from 0.23 to 0.55 under
  the default estimator) is not what the 24 windows give.
- On this hybrid, then, the in-pulse fit improved the trade between found
  and false fits on no host, and on the donors' own tetrodes it raised the
  bar, which the theta offset can also do.
