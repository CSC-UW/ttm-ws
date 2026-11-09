---
title: Carry fits with very large amplitudes
updated: 2026-11-09
---

# Carry fits with very large amplitudes

Some of the carry's fits have a fitted amplitude far above their unit's
usual one, up to about 10^10 times its median. This asks where those
amplitudes come from, how many fits have them, and what they change in the
carry's other fits and in its templates.

The sortings are the ones of TTM-003's two 48 h recordings that were final
when this began, the same as in `investigations/amplitudes-in-overlaps/`: TTM-003-48H (session
`2026-10-20_09-02-12`) and TTM-003-48H-2 (session `2026-11-03_09-01-38`),
each in what was `sortings_carry/main` of its session directory and is
now `main_noguard` (since 2026-11-08 for TTM-003-48H-2 and 2026-11-09
for TTM-003-48H). The recordings are sampled at 30 kHz.

Code, run from the repository root in this workspace's environment, with `R`
standing for `investigations/carry-large-amplitudes/results`:

- `replay_omp.py R/replay_omp.csv TTM-003-48H:6:340117879:0
  TTM-003-48H:91:4929245574:36`, which also writes
  `R/replay_omp_history.csv`, `R/replay_omp_blowup.csv` and
  `R/replay_omp_skip.csv`;
- `census.py`, once per recording with the recording's name and an output
  folder, then `census_summary.py` with that folder and `R`; the per-window
  files `census_<recording>_windows.csv` were copied from that folder to
  `R/census_windows_<recording>.csv`;
- `replay_rebuild.py` with a recording, a window, a tetrode and an output
  file, for the five windows of the template table below
  (`R/replay_rebuild.csv` joins the five outputs);
- `accepted_per_window.py R/accepted_per_window.csv`;
- `guard_medians.py R`, which writes `R/guard_medians_<recording>.csv` and
  `R/guard_rules.csv`;
- `guard_replay.py` with a recording, a window, a tetrode and an output
  file, for the same five windows (`R/guard_replay.csv` joins the five
  outputs);
- `guard_run.py R`, which writes `R/guard_run_windows.csv`,
  `R/guard_run_pairs.csv`, `R/guard_run_units.csv`,
  `R/guard_run_crosstab.csv`, `R/guard_run_tetrodes.csv`,
  `R/guard_run_clock.csv` and `R/guard_run_ccg.csv`;
- `compare_runs.py 2026-11-03_09-01-38 main locomp R locomp_48h2
  main:19:2002 locomp:19:2002` (main being the guarded run, "The fixed
  matcher"; the run names are those before 2026-11-09), which writes the
  files `guard_run.py` writes, with the prefix `locomp_48h2`;
- `compare_spikes.py 2026-11-03_09-01-38 main locomp R locomp_48h2`,
  which writes `R/locomp_48h2_chunk.csv`, `R/locomp_48h2_reasons.csv` and
  `R/locomp_48h2_isi.csv`;
- `extra_fits.py 2026-11-03_09-01-38 main locomp R locomp_48h2 <scratch>
  0 48 90`, which reads `R/locomp_48h2_pairs.csv` and writes
  `R/locomp_48h2_extra_fits.csv` and `R/locomp_48h2_extra_fits_status.csv`,
  with per-fit tables and example snippets in a scratch folder (not
  kept);
- `extra_fits_neighbours.py 2026-11-03_09-01-38 main locomp <scratch>
  R/locomp_48h2_extra_fits_neighbours.csv 0 48 90`;
- `extra_fits_plot.py` with the session, the runs, the scratch folder,
  window 90, a tetrode, a unit, the output PNG and the numbers of
  locomp-only and shared examples, which drew `w90_TT11_u29.png` (12
  locomp-only, 4 shared) and `w90_TT4_u6.png` (8 and 4) in
  `/nvme/neuropixels/tetrode_data/2026-11-03_09-01-38/figures/locomp_extra_fits/`
  (figures are not kept in git);
- `compare_runs.py 2026-10-20_09-02-12 main locomp R locomp_48h` and
  `compare_spikes.py 2026-10-20_09-02-12 main locomp R locomp_48h`, with
  the run names before 2026-11-09 (section "TTM-003-48H with the fixed
  matcher"), which write the same files as for TTM-003-48H-2 above with
  the prefix `locomp_48h`; no cross-correlogram pairs were given, so
  `R/locomp_48h_ccg.csv` holds only its header;
- `unit_drift.py 2026-10-20_09-02-12 main_noguard main 2006
  23,24,2006,31,34 R/locomp_48h_unit2006 37 60 80 95`, with the run names
  since 2026-11-09 (in its two files `main` is that section's locomp and
  `main_noguard` its main), which writes `R/locomp_48h_unit2006_cos.csv`
  (the template cosines of unit 2006) and
  `R/locomp_48h_unit2006_metrics.csv` (quality metrics from each run's
  analyzer).

`census.py`'s per-fit outputs are not kept (the neighbours of the large fits
of TTM-003-48H alone take 953 MB).

## Terms

- The carry, its fits, accepted fits, the fitted amplitude (1 is the
  template's size; the stored `a`, which in these sortings, made before the
  carry's amplitude guard, is the matcher's amplitude; in the guarded run of
  "The guarded run" it is the guarded amplitude and `a_matched` the
  matcher's), the
  neighbour-subtracted snippet and the template update are those of `docs/sorting_pipeline.md` step 5; windows (1800 s) and lead
  spikes are defined in its "Setup and terms", bad intervals in step 1 and
  re-seeding in step 6. The bank of a window is the set of templates the
  carry matched with in it (`carry/bankin_wNN.npz`); the bank after the
  window's template update is `carry/bank_wNN.npz`.
- A fit's frame is its sample index. A large fit is a fit whose amplitude is
  over 10 times the median amplitude of its unit's accepted fits in the same
  window. "Over 100" means over 100 times that median.
- A fit's neighbours are the other fits of its tetrode whose frames are
  within 89 samples of its frame, so that their snippets (30 samples before
  the frame to 60 after) overlap its template.
- The relative change of a unit's template from one window's bank to the
  next is the norm of the difference over the norm of the first.
- The matcher is SpikeInterface 0.105.4's circus-omp
  (`spikeinterface/sortingcomponents/matching/circus.py`), run with the
  carry's settings (step 5.2). It works on a grid of atoms, one per template
  and sample. In passes, counted here from 0, it takes at each sample the
  template with the largest scalar product with the residual, and selects
  that atom where the product is the largest within 180 samples and, divided
  by the template's norm, above 0.25. After each selection it solves the
  amplitudes of the atoms selected fewer than 180 samples (two template
  lengths) from the new one, with a triangular factor whose row for each
  atom was computed when that atom was selected, against the atoms then
  fewer than 180 samples from it. A new row's pivot is 1 minus the squared
  norm of its off-diagonal part, and a pivot at or below the float32 machine
  epsilon (1.2e-7) ends the pass. Nothing stops the matcher from selecting
  an atom it has already selected. Each selection of an atom is called a
  copy of it here (an atom selected three times has three copies), and all
  copies of an atom write their amplitudes to the same cell of the grid, the
  last write kept. The matcher outputs the atoms whose final amplitude is
  above the template's lower bound; the carry sets no upper bound.

## Where the amplitudes come from

`replay_omp.py` reruns the matcher on one tetrode for the 1 s chunk that
holds a given large fit, with the carry's whitened recording, the window's
bank, the carry's amplitude bounds and the 180 samples of traces that
SpikeInterface's chunked processing adds on either side of the chunk. It
runs SpikeInterface's matcher and an instrumented version of its code that
also keeps every selection, inside the bounds or not, with its order, pass
and pivot, and the amplitudes of the large fit's atom after each solve that
included it. In both chunks the stock matcher's output equals the fits the
carry stored, 281 (case A) and 577 (case B), and the instrumented version's
output equals the stock matcher's. The blow-up solve is the first solve that
put the large fit's atom over 100.

| | case A | case B |
|---|---|---|
| fit | TTM-003-48H, window 6, TT1, unit 0 | TTM-003-48H, window 91, TT12, unit 36 |
| stored amplitude | 530,242 | 4,449,540 |
| copies of its atom | 3 (passes 2, 15 and 16) | 1 (pass 1) |
| its amplitude before the blow-up solve, summed over copies | 0.82 to 1.41 (23 solves) | 0.63 to 1.90 (27 solves) |
| the blow-up solve: selection, of all selections | 732nd of 741 | 1,106th of 1,106 |
| atoms in its solved set | 25 | 37 |

- In case A, the atom's second and third copies got pivots of 2.4e-7, twice
  the machine epsilon. In the blow-up solve, after the next selection, the
  three copies got -1,463,420, 933,179 and 530,242, which sum to 1.0, and
  the carry stored the last. The solved set also held copies of three other
  atoms of unit 0, 11, 25 and 190 samples after the fit (2, 2 and 3 copies,
  pivots of 2.4e-7 and 3.6e-7). The same solve gave five other atoms of unit
  0, 190 to 332 samples after the fit, amplitudes from -289 to 551,161;
  later solves changed them, and the one the carry stored, at 332 samples,
  has 0.82.
- In case B, unit 36's atom has one copy. The atom of unit 37 at 274 samples
  before it has four, the last three with pivots of 2.4e-7. The blow-up
  solve, after the matcher's last selection (an atom of unit 39 at 106
  samples before the fit, which got -10.8 and is not in the output), gave
  unit 37's copies -4,090,792, 1,669,631, 1,257,014 and 1,164,147, which sum
  to about 0, and unit 36's atom 4,449,540. The carry stored unit 37's atom
  at 1,164,147 and rejected it on the snr or relative floor. The two atoms
  are 274 samples apart and their templates are 90 samples long.
- Negative amplitudes are below the lower bound and are not in the output.

## How many

`census.py` reads every window's fits and `census_summary.py` sums them
(`R/census_summary.csv`; per window `R/census_windows_TTM-003-48H.csv` and
`R/census_windows_TTM-003-48H-2.csv`; per tetrode `R/large_by_tetrode.csv`).

| | TTM-003-48H | TTM-003-48H-2 |
|---|---|---|
| fits | 845,907,794 | 660,752,788 |
| accepted | 138,680,700 | 131,573,939 |
| large fits | 706,907 | 22,384 |
| large fits outside bad intervals | 30,541 | 22,279 |
| of those, over 100 | 7,065 | 4,965 |
| large fits accepted | 3,219 | 3,284 |
| windows with large fits outside bad intervals | 96 of 96 | 96 of 96 |
| large fits outside bad intervals in a window, median over windows | 311.5 | 241.5 |
| large fits outside bad intervals with another large fit as a neighbour | 61 % | 64 % |

On TTM-003-48H, 532,965 of the large fits lie in window 54, 680 of them
outside bad intervals.

"Outside bad intervals" here and in the next section means not marked as
inside one (reason code 5, `REASON_BAD_PERIOD` in `ttm.carry`). The carry
marks a fit so only when it passes the snr floor (step 5.3.1), so fits
under the floor that lie inside a bad interval are counted as outside. The
counts and shares outside bad intervals in this section and the next
(including the 680 of window 54 and the neighbours table) are therefore
off by an amount not measured.

## Neighbours and templates

The carry scores each fit on its neighbour-subtracted snippet, from which
every other fit of the tetrode the matcher output in the window is
subtracted at its stored amplitude. Of the copies around a large fit, only
each atom's last copy is subtracted, and only when its amplitude is above
the lower bound.

`census_summary.py` takes the neighbours of the large fits outside bad
intervals, leaving out neighbours that are large or inside bad intervals,
and counts each once.

| | TTM-003-48H | TTM-003-48H-2 |
|---|---|---|
| neighbours | 111,386 | 58,403 |
| accepted | 2.0 % | 2.9 % |
| failed the cosine rule (step 5.3.3) | 64 % | 64 % |
| matched-filter snr below 0 | 13 % | 13 % |
| absolute matched-filter snr over 100 | 13 % | 15 % |
| all fits outside bad intervals: accepted | 16.5 % | 19.9 % |

The template update averages snippets of a unit's accepted lead spikes taken
from the window's traces minus its accepted fits at their stored amplitudes,
each with the unit's own fit added back, and blends the mean into the old
template at 0.2. Rejected fits are not subtracted there, unlike in the
scoring snippet. From one window's bank to the next, the relative change of
a unit's template has a median of 0.021 (TTM-003-48H) and 0.024
(TTM-003-48H-2) and a 99th percentile of 0.09 on both (`census.py`; changes
over 0.3 in `R/template_changes.csv`).

`replay_rebuild.py` reruns one tetrode's scoring, admission and template
update in one window from the stored fits, once with the stored amplitudes
and once with every large fit set to its unit's median
(`R/replay_rebuild.csv`). With the stored amplitudes it gives the bank the
carry saved and the carry's reason code for every fit, in all five windows
below.

| recording, window, tetrode, unit | relative change | template norm before | after | after, large fits set to the median |
|---|---|---|---|---|
| TTM-003-48H, 68, TT2, 2012 | 0.35 | 9.74 | 11.91 | 9.69 |
| TTM-003-48H-2, 29, TT12, 33 | 0.57 | 16.19 | 22.13 | 16.23 |
| TTM-003-48H-2, 34, TT2, 2003 | 1.03 | 10.33 | 18.58 | 10.27 |
| TTM-003-48H-2, 37, TT2, 2001 | 52.7 | 11.30 | 602.46 | 11.21 |
| TTM-003-48H-2, 88, TT15, 2013 | 0.41 | 13.64 | 18.02 | 13.58 |

- With the large fits set to the median, 0.0025 to 0.013 % of the tetrode's
  fits get a different reason code (accepted, or rejected by a different
  rule), and the tetrode's accepted fits change by 0, +8, -18, +1 and 0 in
  the five windows, in the table's order.
- `accepted_per_window.py` counts each unit's accepted fits per window
  (`R/accepted_per_window.csv`). Unit 2001 of TTM-003-48H-2 (TT2), a
  re-seeded unit present from window 13, has 384,574 accepted fits in
  windows 13 to 37, 15,268 of them in window 37, and none in windows 38 to
  95. Its template keeps the norm of 602.5 to the last window; the update
  needs 100 accepted fits. Unit 2003, on the same tetrode, has 266 to 998
  accepted fits per window in windows 25 to 37 and 10,307 to 11,640 in
  windows 90 to 95.
- The multi-unit stage of the analyzer (step 8) refits each sorted spike's
  amplitude and does not read the stored ones.

## A candidate fix

`replay_omp.py` also runs its instrumented version of the matcher with one
change: an atom that already has a copy is not selected again, and its
scalar product is set to minus infinity (`R/replay_omp_skip.csv`).

| | case A | case B |
|---|---|---|
| largest amplitude in the output, stock | 530,242 | 4,449,540 |
| with the change | 3.43 | 1.83 |
| the large fit's atom, with the change | 1.40 | 0.89 |
| fits in the output, stock / with the change | 281 / 292 | 577 / 603 |
| fits in one output only | 23 | 68 |
| fits in both with a stock amplitude of 10 or less | 274 | 554 |
| of those, amplitude differs by over 0.05 | 27 | 65 |

## The guard

A guard in the carry would reset the amplitudes of large fits before
scoring, admission and the template update. The replay above set them to
the median of the unit's accepted fits in the same window, which the carry
knows only after admission. A guard needs a reference that does not depend
on admission. The rules compared, each named by what it flags and what it
sets the flagged fits to:

- the replay's rule: over 10 times the median of the unit's accepted fits
  in the window, set to that median;
- the previous window's rule: over 10 times that median in the previous
  window, set to it;
- over 10, set to 1;
- over 10, set to 10.

`guard_medians.py` takes, per unit and window, the median amplitude of the
unit's accepted fits, as the carry decided them (`reason_carry`, before
the readmit of TTM-003-48H; `census.py` reads the decisions after it, so
its accepted total is 186 lower), in `R/guard_medians_<recording>.csv`.
It counts the fits each rule flags over all fits, bad intervals included
(`R/guard_rules.csv`); here the previous window's rule flags nothing in
window 0 or for a unit without a previous window:

| | TTM-003-48H | TTM-003-48H-2 |
|---|---|---|
| median of the medians | 1.01 | 0.99 |
| 1st to 99th percentile | 0.61 to 1.29 | 0.67 to 1.30 |
| smallest and largest | 0.27 and 1.54 | 0.42 and 1.74 |
| fits over 10 times the window's median | 706,907 | 22,384 |
| fits over 10 times the previous window's median | 754,946 | 22,390 |
| fits over 10 | 785,215 | 22,798 |
| over 10 times the window's median and over 10 | 681,389 | 21,778 |

A fixed bound of 10 is thus 7.7 to 16.5 times the median for 98 % of the
units and windows. Of the fits over 10 times the window's median, 96 % and
97 % are over 10; of the fits over 10, 87 % and 96 % are over 10 times the
window's median.

`guard_replay.py` replays the five windows of the template table, as
`replay_rebuild.py` does, under the four rules and with the stored
amplitudes. Its previous window's rule uses over 10, set to 1, for a unit
without a previous window. Against the replay's rule, over 10 set to 1:

- flags 37, 61, 86, 10 and 50 fits in the five tetrode-windows (in the
  order of the template table), against 32, 60, 83, 10 and 51;
- gives the five changed units' templates within 8e-5 (relative norm of
  the difference) of the replay's, and unit 2001's the same template, with
  its norm at 0.99 of its value before the window (53.3 times with the
  stored amplitudes);
- gives the other templates of the five tetrodes within 1.2 % of the
  replay's. The largest is unit 2 of TTM-003-48H at window 68, which has
  4,489 accepted fits against 4,488; with over 500 lead spikes the update
  averages a seeded random draw of 500 (step 5.5), and a different set of
  accepted fits gives a different draw. With the stored amplitudes the
  same template is 1.6 % from the replay's;
- gives the same reason code to 99.998 % to 100 % of each tetrode's fits,
  and the same number of accepted fits per tetrode (unit 2 gains one and
  another unit of its tetrode loses one).

Over 10 set to 10 changes the templates by up to 1.7 % and the tetrodes'
accepted counts by -10 to +15. With the stored amplitudes, two templates
besides the five come out 0.28 (unit 2015 of TTM-003-48H-2 at window 88)
and 0.12 (unit 3 of TTM-003-48H at window 68) from the replay's. The carry
adopted over 10 set to 1 on 2026-11-07 (`CarryParams.amp_guard` and
`amp_guard_to`, `docs/sorting_pipeline.md` step 5.2).

## The guarded run

TTM-003-48H-2 was sorted again with the guard, starting on 2026-11-07
(`ttm-sort --run amp_guard`, in `sortings_carry/amp_guard`), from run
main's binary, seed bank, whitening and re-seed sorts. The two runs' carry
parameters differ only in `amp_guard` and `amp_guard_to`. `guard_run.py`
compares them. Units 0 to 39 come from the seed bank and have the same ids
in both runs. The runs number their re-seeded units in the order they add
them, so `guard_run.py` pairs the units the two runs add on the same
tetrode after the same window by the cosine of their templates
(`R/guard_run_pairs.csv`). Each run adds 16 units; 13 pairs form, each at
a cosine of 1.0, and three units of each run have no partner (best cosines
of 0.80 to 0.94 to the other run's bank). Unit ids below are main's unless
the guarded run is named. Tetrodes are numbered from 1. On 2026-11-08 the
guarded run became `sortings_carry/main`, and run main was renamed
`main_noguard`; `guard_run.py` and this section keep the earlier names.

| | main | amp_guard |
|---|---|---|
| fits | 660.8 M | 688.1 M |
| accepted fits | 131.6 M | 132.5 M |
| fits with a matched amplitude over 10 | 22,798 | 24,438 |
| of those, accepted | 3,321 | 2,977 |
| template changes over 0.3 between windows | 4 | 0 |
| largest template change | 52.7 | 0.195 |
| carry, wall time (main's includes the re-seed sorts) | 12.7 h | 11.5 h |

- Window 0 has the same fits in both runs. The guard reset 53 to 409 fits
  per window (82 in window 0). Per window, the guarded run accepts 1.0 %
  fewer to 2.0 % more fits (`R/guard_run_windows.csv`). In the guarded run
  the fits over 10 were scored, admitted and subtracted at amplitude 1, in
  main at their matched amplitude.
- Of the guarded run's 27.3 M more fits, 25.4 M are on TT2 and 2.0 M on
  TT10; the other tetrodes differ by 0.4 M or less
  (`R/guard_run_tetrodes.csv`).
- Main's four template changes over 0.3 are the TTM-003-48H-2 rows of the
  template table above. Main also has changes of 0.1 to 0.3 where the
  guarded run's are under 0.1: unit 2001 in window 15, 38 in window 23,
  2006 in window 75 and 2015 in windows 88, 90, 91, 93 and 94. The guarded
  run's largest change, unit 1 in window 16, is 0.199 in main
  (`R/guard_run_units.csv`).
- Unit 33 (TT12): after its template change in window 29, main accepts
  35 % and 40 % fewer of its fits than the guarded run in windows 30 and
  31, and 11 % fewer over windows 30 to 40 (310,780 against 350,167). In
  window 40 the two runs' templates of unit 33 still differ by 0.12 (the
  norm of the difference over main's norm). Main's unit 2006 (TT9, 2007 in
  the guarded run) has 13 % fewer accepted fits in windows 76 to 80, after
  its change in window 75.
- TT4 to TT12 are the tetrodes with obvious spikes in the experimenter's
  notes on TTM-003-48H (`subjects/ttm-003/experiments/TTM-003-48H.toml`).
  TTM-003-48H-2's manifest says TT6, TT7 and TT9 probably moved since, and
  that other tetrodes may have moved but were not checked. Leaving TT10 to
  the next bullet, the 31 units of TT4 to TT9, TT11 and TT12 have accepted
  totals in the guarded run 2.0 % below to 1.7 % above main's, 23 of them
  within 1 %. Of main's accepted fits on these tetrodes, 93.7 % have an
  accepted fit of the paired unit in the guarded run within 0.3 ms (and 93.7
  % of the guarded run's have one of the paired unit in main). Of all of
  main's, 1.5 % have instead an accepted fit of another unit, 4.7 % only a
  fit that is not accepted and 0.1 % no fit. Per unit, 85.4 % to 99.3 % have
  an accepted fit of the paired unit. The pooled share falls from 100.0 % in
  window 0 to 95.5 % in window 5 and is 92.3 % to 94.7 % in each window from
  10 on, and in windows 1 to 95 the two runs' templates on these tetrodes
  differ by a median of 0.033.
- TT10: after window 12 the guarded run adds its unit 2002 from a re-seed
  cluster whose best cosine to the guarded run's bank after window 12's
  update is 0.799 (the run's `ttm-sort.log`), under the 0.8 that adds a unit
  (step 6). Against main's bank, whose TT10 templates differ from the
  guarded run's by 0.027 to 0.034 in window 13, the same cluster's best
  cosine is 0.801 (unit 19, `cos_first` in `R/guard_run_pairs.csv`), so main
  does not add it. Main adds unit 2010 after window 60, at a cosine of 0.94
  to the guarded run's 2002 in window 61's bank. Of the guarded run's 2002's
  accepted fits, main accepts 36 % as 2010 and 25 % as 19, and fits another
  23 % as 19 without accepting them (`R/guard_run_crosstab.csv`). Of 2002's
  accepted fits in windows 61 to 95, main accepts 78 % (606,148 of 776,614)
  as 2010, and 85.6 % of 2010's accepted fits (606,333 of 708,701) have an
  accepted fit of the guarded run's 2002 within 0.3 ms. The guarded run's
  cross-correlogram of its units 19 and 2002 is 1.45 times higher at lags up
  to 1 ms than at 10 to 20 ms (1.46 for main's 19 and 2010,
  `R/guard_run_ccg.csv`).
- Unit 2001 (TT2) has accepted fits in every window from 13 to 95 in the
  guarded run, 1,489,506 in all and 7,444 to 35,816 per window after
  window 37. Main accepts 47 % of them as unit 2000, 22 % as main's 2001
  (all before window 38) and 4 % as 2009, and fits another 18 % as 2000
  without accepting them. Main's 2005 has 63 % of its accepted fits among
  the guarded run's accepted fits of unit 2, and main's 2009 51 % among
  those of the guarded run's 2001.
- Units 2, 2000 and 2001 in both runs, and main's 2005 and 2009, have
  90 % to 97 % of their spikes in one tenth of the 300-sample cycle that
  TT15's units follow in TTM-003-48H
  (`docs/reports/2026-10-26_ttm003_bad_periods.md`, section 7), against a
  median of 10.4 % to 10.5 % over all units (10 % for spikes spread
  evenly). Every unit over 20 % is on TT1 (unit 0, 99.7 %), TT2 or TT15
  (`R/guard_run_clock.csv`).
- Summed over windows, the guarded run's matching took 546 min against
  main's 523 (4.5 % longer, with 4.1 % more fits; `R/guard_run_windows.csv`).
  Main ran the MountainSort5 re-seed sorts and the guarded run read them
  from main's folder: in the seven re-seed windows the work outside
  matching took 90 min in main and 12 min in the guarded run, and in the
  other 89 windows 152 and 134 min. Times outside matching differ by
  minutes between the runs even for the same fits (2.9 against 1.1 min in
  window 0); the other load on the machine was not recorded for either
  run. The table's wall times run from the carry's first line to its last
  window's line in each run's `ttm-sort.log`.

## The fixed matcher

TTM-003-48H-2 was sorted a third time, starting on 2026-11-08, into
`sortings_carry/locomp`. In this section main is the guarded run
(`amp_guard` in "The guarded run"), `sortings_carry/main` until
2026-11-09 and `main_stockguard` since, and locomp is the new run, which
became `main` on 2026-11-09. Locomp ran SpikeInterface 0.105.4 with the
circus-omp fix (`docs/SETUP.md`, "Pinned packages"). Where "Terms"
describes the stock matcher solving with a triangular factor whose rows
were stored when each atom was selected, the fixed matcher, after each selection, re-fits the
selected atoms within the vicinity (`vicinity` 2, two template lengths)
that share a wire with the new one, from a fresh factor of their overlaps
and the current residual, with a least-squares solve when the atoms are
linearly dependent. It never selects an atom it already holds, and a
dependent atom does not end the pass. Locomp read main's binary, seed
bank, whitening and re-seed sorts (its `carry_params.json`, `inputs`), and
its carry parameters are main's, the guard included; only the
SpikeInterface version differs. `compare_runs.py` is `guard_run.py` with
the session, the runs and the cross-correlogram pairs as arguments, and
with a second pairing pass: units still unpaired after the first are
paired with the other run's unpaired units of the same tetrode added after
another window, by the cosine in the first bank that holds both, down to
0.95 as in the first pass. `compare_spikes.py` counts accepted fits and all
fits by their position in the 1 s chunks the carry matches in, the fits
per admission reason, and the intervals between consecutive spikes of the
32 seed units of TT4 to TT12 in the exported sortings.

| | main | locomp |
|---|---|---|
| fits | 688.1 M | 783.3 M |
| accepted fits | 132.46 M | 137.17 M |
| fits with a matched amplitude over 10 | 24,438 | 875 |
| of those, accepted | 2,977 | 9 |
| largest matched amplitude | 1.7e7 | 150 |
| template changes over 0.3 between windows | 0 | 0 |
| largest template change | 0.195 | 0.198 |
| matching, summed over windows | 546 min | 560 min |
| carry, wall time | 11.5 h | 11.7 h |

- Locomp accepts 4.7 M (3.6 %) more fits than main.
- Window 0 has the same bank in both runs, so its fits differ only by the
  matcher. Locomp makes 1.9 % more fits there and accepts 1.0 % more
  (1,154,286 against 1,143,258). On TT4 to TT12, 99.0 % of main's accepted
  fits have an accepted fit of the same unit in locomp within 0.3 ms, and
  98.0 % of locomp's have one in main; most of the others have only a fit
  that is not accepted in the other run (0.8 % and 1.6 %).
- Over all windows on TT4 to TT12, 93.6 % of main's accepted fits have an
  accepted fit of the paired unit in locomp within 0.3 ms, 1.7 % instead an
  accepted fit of another unit, 4.7 % only a fit that is not accepted and
  0.01 % no fit; 90.1 % of locomp's have an accepted fit of the paired unit
  in main. Main's share falls steadily from 99.0 % in window 0 to 95.0 % in
  window 10 and is 92.0 % to 95.0 % in each window from 10 on. In windows
  1 to 95 the two runs' templates on these tetrodes differ by a median of
  0.036 (the norm of the difference over main's norm; 0.014 in window 1).
  Between the run without the guard and the guarded run, computed the same
  way on the same tetrodes, the share is 92.2 % and the median difference
  0.032 (93.7 % and 0.033 without TT10, against 93.5 % and 0.038 here).
- Of the 36 units of TT4 to TT12 that both runs hold from the same window,
  locomp accepts more fits than main for 35, from 1.4 % fewer to 12.8 %
  more (median 3.7 % more; `R/locomp_48h2_units.csv`). On TT5 main adds
  its unit 2008 after window 48 and locomp its unit 2010 after window 60,
  with a cosine of 0.977 between them in window 61's bank. Over windows 61
  to 95 locomp's 2010 has 4.4 % more accepted fits than main's 2008, and
  85 % of main's 2008's accepted fits in those windows have an accepted
  fit of locomp's 2010 within 0.3 ms. In windows 49 to 60, where locomp has
  no such unit, main's 2008 has 83,294 accepted fits.
- Main accepts fewer fits late in the 1 s chunks than early. Per window,
  the ratio of its accepted fits in the last tenth of the chunks to those
  in the first tenth has a median over windows of 0.981 (range 0.953 to
  1.011), and the same ratio for all its fits a median of 0.881. Locomp's
  medians are 1.000 and 1.000. Locomp's extra accepted fits are 2.4 % of
  main's in the first tenth of the chunks and rise steadily to 4.5 % in
  the last (`R/locomp_48h2_chunk.csv`).
- For the 32 seed units of TT4 to TT12, locomp's sorting has 3.9 % more
  spikes than main's, and 17 % more intervals of 1.5 to 1.73 ms between
  consecutive spikes of a unit, 14 % more of 2 to 4 ms, 9 % more of 5 to
  7 ms, 5 % more of 10 to 15 ms, 2 % more of 30 to 50 ms and 1 % more of
  50 to 100 ms (`R/locomp_48h2_isi.csv`). Neither sorting has intervals
  under 1.5 ms. Over all tetrodes, the refractory rule
  (`docs/sorting_pipeline.md` step 5.3.5) rejects 7.14 M of locomp's fits
  and 5.57 M of main's, equal to 5.2 % and 4.2 % of each run's accepted
  fits (`R/locomp_48h2_reasons.csv`).
- The hybrid ground truth of `investigations/carry-matchers/` adds 21
  known units to the first 12 windows of TTM-003-48H (not 48H-2). It comes
  in two versions:
  - one referenced to the global median;
  - one referenced to the aligned median that production uses, with its
    seed bank sorted again on that reference.
  The carry there runs per tetrode, as in production, and the hybrid's
  fixed arms ran the same circus-omp fix as locomp (`fixed_extra.py`,
  "What the circus-omp fix adds per tetrode" there). The fix adds, net,
  accepted fits of the known units within 10 samples of one of their
  unit's known spikes (true fits) and accepted fits that are not (false
  fits):
  - 11,421 true and 27,151 false on the global-median version;
  - 8,595 true and 25,853 false on the aligned version, where per-tetrode
    small- and large-unit F1 go from 0.812 and 0.918 to 0.810 and 0.916.
- On the global-median version, eight units gain over 1,000 false fits
  each (1,195 to 9,540, 27,636 in all) and one loses 2,124. Before the
  fix, 59 % to 92 % of those eight units' accepted fits were true.
- On the same version, with each accepted fit's interval to the nearest
  other accepted fit of its unit, the false fits rise by 23, 21, 19, 16,
  9, 4 and 1.4 % in the bins starting at 1.5, 2, 3, 5, 10, 30 and 100 ms,
  and the true fits by 6.2 % in the first bin and 2.0 % or less in the
  others (`results/fixed_extra_interval.csv` there).
- Locomp's 875 fits over 10 include 738 in window 78, on 10 tetrodes, 386
  of them marked as inside bad intervals (reason code 5, which is set
  only for fits that pass the snr floor).
- Main adds 16 units and locomp 15. Twelve pairs form between units added
  after the same window, each at a cosine of 1.0, among them unit 2002 of
  TT10, which both runs add after window 12; the re-seed cluster's best
  cosine to the run's bank after window 12's update is 0.799 in main and
  0.786 in locomp (each run's `ttm-sort.log`). Two pairs form across
  windows: TT5's above, and on TT2 main's 2010 (added after window 72)
  with locomp's 2008 (after window 60), at a cosine of 0.9675 in window
  73's bank. Main's 2004 (TT2) and 2014 (TT15) and locomp's 2006 (TT2)
  stay unpaired, with best cosines of 0.80 to 0.93 to the other run's bank
  (`R/locomp_48h2_pairs.csv`). The cross-correlogram of units 19 and 2002
  (TT10) is 1.45 times higher at lags up to 1 ms than at 10 to 20 ms in
  main and 1.50 in locomp. In both runs every unit with over 20 % of its
  spikes in one tenth of the 300-sample cycle is on TT1, TT2 or TT15
  (`R/locomp_48h2_clock.csv`).
- Locomp's matching took 2.5 % longer summed over windows, with 13.8 %
  more fits. Of its 95.3 M more fits, 38.4 M are on TT2
  (`R/locomp_48h2_tetrodes.csv`).

## The fixed run's extra fits

As in "The fixed matcher", main is the guarded run and locomp the run with
the fix. `extra_fits.py` looks at the accepted fits that one of the two
runs has and the other lacks, on the whitened traces both ran on, in
windows 0, 48 and 90 on TT4 to TT12. Window 0, with the same bank in both
runs, isolates the matcher. A locomp-only fit is an accepted fit of locomp
with no accepted fit of the paired unit in main within 9 samples (0.3 ms),
and a main-only fit the reverse; a shared fit has one. The peeled cosine
is the cosine between the template and the neighbour-subtracted snippet,
which admission rule 3 of `docs/sorting_pipeline.md` step 5.3 tests. For
each fit the script records:
- what the other run had within 9 samples;
- its stored amplitude over the unit's median accepted amplitude in the
  window, snr and peeled cosine;
- the same snr and cosine in the other run's model. That model is the
  other run's residual (the traces less all its fits, as the carry's
  scoring computes it), with its fits of the paired unit within 9 samples
  added back, projected on the fit's own template at the fit's frame; the
  snr is over the fit's own run's matched-filter noise for the unit;
- the interval to the nearest shared fit of the unit;
- whether the same run accepted a fit of another unit of the tetrode
  within 0.5 ms.

Medians, and shares of fits (`R/locomp_48h2_extra_fits.csv`):

| window | class | fits | amplitude / median | snr | peeled cosine | snr in the other run | cosine in the other run | passes snr and cosine in the other run | another unit accepted within 0.5 ms (same run) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | locomp-only | 17,936 | 0.86 | 4.90 | 0.57 | 4.34 | 0.49 | 9.8 % | 20.8 % |
| 0 | main-only | 8,608 | 0.83 | 4.85 | 0.57 | 4.38 | 0.52 | 16.6 % | 19.4 % |
| 0 | shared | 892,873 | 1.00 | 6.00 | 0.66 | 5.99 | 0.66 | 99.8 % | 9.3 % |
| 48 | locomp-only | 73,475 | 0.88 | 4.87 | 0.64 | 4.09 | 0.51 | 14.4 % | 16.1 % |
| 48 | main-only | 50,690 | 0.88 | 4.93 | 0.64 | 3.93 | 0.53 | 12.3 % | 11.6 % |
| 48 | shared | 721,103 | 1.01 | 5.92 | 0.70 | 5.90 | 0.70 | 99.6 % | 6.4 % |
| 90 | locomp-only | 140,420 | 0.87 | 5.00 | 0.58 | 4.13 | 0.47 | 12.4 % | 23.5 % |
| 90 | main-only | 83,565 | 0.86 | 5.02 | 0.58 | 4.03 | 0.49 | 13.8 % | 18.0 % |
| 90 | shared | 1,086,036 | 1.02 | 6.28 | 0.66 | 6.26 | 0.66 | 99.5 % | 11.9 % |

Shared fits are locomp's, scored in main's model. "Passes" counts an snr
of 4.5 or more and a cosine of 0.5 or more; the relative floor and the
refractory rule are not applied.

- In every window, locomp-only and main-only fits look alike: about 0.86
  of their unit's median amplitude, an snr of about 4.9 and a peeled
  cosine of 0.57 to 0.64, against 1.0, 5.9 to 6.3 and 0.66 to 0.70 for
  shared fits. Locomp has 2.1, 1.4 and 1.7 times as many as main in the
  three windows.
- Main has a fit within 9 samples at 96 to 98 % of locomp-only fits, and
  a fit of the paired unit at 76 to 94 % of them
  (`R/locomp_48h2_extra_fits_status.csv`). Of locomp-only fits, main's fit
  of the paired unit was rejected at 61 to 72 % by the snr or relative
  floor, at 5 to 17 % by the cosine rule and at 2 to 4 % by the
  refractory rule. At 2 to 14 % main accepted another unit instead, and at
  0.6 to 7 % it had only another unit's fit, not accepted.
- Scored in the other run's model, 10 to 14 % of locomp-only fits and 12
  to 17 % of main-only fits pass the snr and cosine rules. Fits of either
  class score lower there than in their own run, by 0.5 to 1.0 in snr.
- 13.6, 5.6 and 11.9 % of locomp-only fits lie within 3 ms of a shared fit
  of their unit, against 7.3, 3.6 and 8.0 % of shared fits (to the nearest
  other shared fit).
- Locomp has more fits within 89 samples of locomp-only fits than main
  has: 5.1 against 4.1, 4.2 against 3.0 and 6.0 against 4.4 per fit, each
  run's fits of the same unit id within 9 samples left out. Around shared
  fits the excess is 0.06 to 0.48 per fit
  (`R/locomp_48h2_extra_fits_neighbours.csv`). Where the paired units'
  ids differ (TT5 in window 90, TT6 in windows 48 and 90), main's fit of
  the paired unit counts as a neighbour, which makes the excess slightly
  smaller than it is. The same count was not made around main-only fits.
- `w90_TT11_u29.png` and `w90_TT4_u6.png` (the figures folder above) show
  random examples in window 90. Unit 29 (TT11) has the largest net gain
  (locomp-only minus main-only fits) over its shared fits among the seed
  units there (0.18); unit 6 (TT4), third (0.10), is on another tetrode.
  In 19 of the 20 locomp-only panels main has a fit of the unit at the
  same time, drawn with nearly the same amplitude, and did not accept it.
- `investigations/carry-matchers/fixed_only.py` makes the same split on
  the aligned version of the hybrid, where the truth is known, comparing
  stock and fixed circus-omp per tetrode over 12 windows
  (`results/fixed_only_aligned_seed.csv` there):
  - 25.1 % of the fixed-only fits of the ground-truth units are true and
    25.2 % of the stock-only fits, against 91.9 % of shared fits;
  - fixed-only fits have a median amplitude of 0.82 of the unit's median,
    snr 5.2 and peeled cosine 0.53, and 25 % have another unit's accepted
    fit within 0.5 ms;
  - the share of fixed-only fits that is true is 19 % where stock rejected
    its fit of the unit by the snr or relative floor, 38 % by the cosine
    rule, 11 % by the refractory rule, 8 % where stock accepted another
    unit, 13 % where it had another unit's fit and did not accept it, and
    52 % (of 73 fits) where it had no fit
    (`results/fixed_only_status_aligned_seed.csv` there, which also holds
    the stock-only shares).

  Weighting those shares by the mix of main's decisions behind 48H-2's
  locomp-only fits gives an expected true share of 23, 19 and 21 % in the
  three windows. The stock arm's shares, weighted the same way, give 21,
  19 and 18 % for main-only fits. The hybrid's mix differs from 48H-2's
  (the cosine rule is behind 39 % of the hybrid's fixed-only fits, against
  5 to 17 % here). The stock arm's share for "no fit" rests on 2 fits, and
  the fixed arm's (52 %, 73 fits) adds 1.1 to 1.9 points to locomp's
  estimate.

## TTM-003-48H with the fixed matcher

TTM-003-48H was sorted again with the guard and the circus-omp fix,
starting on 2026-11-08, into `sortings_carry/locomp`, which became its
`main` on 2026-11-09. In this section main is the run that was
`sortings_carry/main` before then, now `main_noguard`, and locomp is the
new run. Locomp read main's binary, seed bank, whitening and re-seed sorts.
Unlike on TTM-003-48H-2, the runs differ in more than the matcher:

- main has no guard;
- at each re-seed, main's snr divided by noise from SpikeInterface's
  unseeded draw of 20 random chunks, and locomp's by the mean MAD noise
  over the window's 0.5 s chunks clear of the tetrode's bad periods
  (`seed_noise_chunk_s` 0.5); both runs start from main's seed bank;
- main's carry admitted fits under the pulse rule of
  `docs/sorting_pipeline.md` step 5.4 up to 100 ms after each pulse's
  offset, and locomp's up to 5 ms. Main's saved decisions were replayed
  with the 5 ms span on 2026-11-06 (`readmitted` in its
  `carry_params.json`), which dropped 112 fits admitted more than 5 ms
  after an offset and 61 the rule had admitted inside bad periods, but its
  template updates had used the 100 ms span.

Window 0, which starts from the same bank in both runs, is the only window
where the matcher is nearly the only difference. Per-window figures are
from `R/locomp_48h_windows.csv`; the carry's wall time is the sum of the
log's per-window totals.

| | main | locomp |
|---|---|---|
| fits | 845.9 M | 1,006.5 M |
| accepted fits | 138.68 M | 147.31 M |
| fits with a matched amplitude over 10 | 785,215 | 11,009,080 |
| of those, accepted | 3,281 | 404 |
| template changes over 0.3 between windows | 1 | 0 |
| largest template change | 0.350 | 0.142 |
| matching, summed over windows | 794 min | 884 min |
| carry, wall time (main's includes the re-seed sorts) | 17.4 h | 18.0 h |

- Locomp accepts 8.6 M (6.2 %) more fits than main, and in every window
  more, from 1.5 % (window 0) to 8.8 % more.
- In window 0 locomp makes 1.9 % more fits and accepts 1.5 % more
  (1,142,610 against 1,125,693). On TT4 to TT12, 98.8 % of main's accepted
  fits have an accepted fit of the same unit in locomp within 0.3 ms, and
  97.1 % of locomp's have one in main; most of the others have only a fit
  that is not accepted in the other run (1.1 % and 2.5 %).
- Over all windows on TT4 to TT12, 91.4 % of main's accepted fits have an
  accepted fit of the paired unit in locomp within 0.3 ms, 2.4 % instead
  an accepted fit of another unit, 6.2 % only a fit that is not accepted
  and 0.01 % no fit; 85.3 % of locomp's have an accepted fit of the paired
  unit in main. Main's share is 96.9 % in window 1 and 93.6 % in window
  10, and from window 10 on 88.7 % to 93.6 % per window (median 90.8 %,
  against 93.2 % on TTM-003-48H-2). In windows 1 to 95 the two runs'
  templates on these tetrodes differ by a median of 0.044 (0.015 in
  window 1; `R/locomp_48h_units.csv`).
- Main's one change over 0.3 is unit 2012 of TT2 in window 68, one of the
  five in the template table above.
- Windows 1, 53 and 54 hold the events in which the tetrodes on
  even-numbered channels (TT1 to TT4 and TT13 to TT16) become louder
  together, seven of the eight from 2,287 to about 2,700 s and six from
  96,900 to 97,560 s (`docs/reports/2026-10-26_ttm003_bad_periods.md`).
  Locomp's fits over 10 are all reset by the guard, and 10.9 M of them are
  in these three windows (178,446, 1,351,262 and 9,365,809); main has
  730,348 of its 785,215 fits over 10 there. Locomp makes 2.2, 1.8 and 2.5
  times main's fits in these windows, and its matching there took 19.9,
  18.5 and 56.0 min against main's 6.5, 8.3 and 8.1. The bad-period rule
  (reason 5) rejects 24.0 M of locomp's fits and 4.4 M of main's over the
  recording, 22.8 M and 3.95 M of them in these windows
  (`R/locomp_48h_reasons.csv`).
- Locomp makes 160.5 M more fits than main, 29.8 M of them in those three
  windows. Over the whole recording, 28.1 M of the excess are on TT10 and
  28.0 M on TT2 (`R/locomp_48h_tetrodes.csv`).
- Of the 42 unit pairs of TT4 to TT12 that both runs hold, locomp accepts
  more fits for all 42. For 41 the excess is 0.4 % to 27.8 % (median
  6.7 %, `R/locomp_48h_units.csv`). The other is unit 2006 of TT9, below.
- Main accepts fewer fits late in the 1 s chunks than early: the ratio of
  its accepted fits in the last tenth of the chunks to those in the first
  has a median over windows of 0.970 (range 0.933 to 0.995), and for all
  its fits 0.875. Locomp's medians are 1.001 and 1.000. Locomp's extra
  accepted fits are 4.2 % of main's in the first tenth of the chunks and
  rise steadily to 7.7 % in the last (`R/locomp_48h_chunk.csv`).
- For the 36 seed units of TT4 to TT12, locomp's sorting has 6.9 % more
  spikes than main's, and 28 % more intervals of 1.5 to 1.73 ms between
  consecutive spikes of a unit, 22 % more of 2 to 4 ms, 14 % more of 5 to
  7 ms, 8 % more of 10 to 15 ms, 4 % more of 30 to 50 ms and 2 % more of
  50 to 100 ms (`R/locomp_48h_isi.csv`). The refractory rule rejects
  10.17 M of locomp's fits and 6.86 M of main's, 6.9 % and 4.9 % of each
  run's accepted fits (`R/locomp_48h_reasons.csv`).
- Unit 2006 of TT9 is added by both runs after window 36, with the same
  template, and is in the bank for 59 windows. In main it stays small:
  3,679 spikes, at most 560 accepted fits in a window, and a template that
  changes in 7 of the 59 windows. Locomp's template changes in 43, in
  every window from 55 to 94. Locomp accepts 1,660 of the unit's fits in
  windows 37 to 56 (main 1,015) and 79,379 in windows 57 to 95 (main
  2,664). The two runs' templates of the unit differ by 0.10 (as in the
  units table) from window 41 to 55, and from then on the gap grows. The
  largest cosine between them over shifts of up to 10 samples, in each
  run's bank after the window's update (`carry/bank_wNN.npz`), is 1.00 in
  window 37, 0.97 in window 60, 0.82 in window 80 and 0.62 in window 95.
  Over the same windows locomp's unit has a cosine to TT9's unit 23 that
  goes from 0.22 to 0.72, and to unit 24 from 0.58 to 0.74, while main's
  stays at 0.23 to 0.29 and 0.53 to 0.57 (`R/locomp_48h_unit2006_cos.csv`).
  In main, 42,845 of locomp's 81,039 accepted fits of the unit are fits of
  2006 that are not accepted, 24,231 are fits of unit 24 or 23 that are not
  accepted, 10,901 are accepted fits of 24 or 23, 2,504 are accepted fits
  of 2006 and 558 have no fit (`R/locomp_48h_crosstab.csv`). In the two
  analyzers the unit has a template snr of 3.4 in locomp and 5.3 in main,
  an ISI violation ratio of 0.14 and 0.00, an isolation distance of 12.6
  and 7.8, and a presence ratio of 0.57 and 0.41 (at most about 0.61 for
  a unit added after window 36). Units 23 and 24 have isolation distances
  of 39.3 and 37.0 in locomp, against 57.4 and 46.8 in main
  (`R/locomp_48h_unit2006_metrics.csv`).
- On TT11 the runs' templates of units 31 and 34 drift apart steadily,
  from a difference of 0.04 in window 12 to 0.44 and 0.43 in window 95.
  Over windows 84 to 95 locomp accepts 0.91 times main's fits of unit 31
  and 1.46 times of unit 34 (`R/locomp_48h_units.csv`). Their quality
  metrics are close in the two analyzers: isolation distance 15.7 and 25.0
  in locomp, 17.2 and 23.9 in main (`R/locomp_48h_unit2006_metrics.csv`).
- Main adds 16 units and locomp 15. Fourteen pairs form between units
  added after the same window, each at a cosine of 1.0. One pair forms
  across windows: on TT15 main's 2014 (added after window 72) with
  locomp's 2010 (after window 48), at a cosine of 0.972 in window 73's
  bank. Main's 2015 (TT2, after window 84) stays unpaired, with a best
  cosine of 0.85 to locomp's bank (`R/locomp_48h_pairs.csv`). In both runs
  every unit with over 20 % of its spikes in one tenth of the 300-sample
  cycle is on TT1, TT2, TT3 or TT15; the one on TT3 is unit 2008, with 34
  spikes (`R/locomp_48h_clock.csv`).

## Reading

Conjecture, not confirmed.

- In both chunks replayed, the large amplitudes come from circus-omp
  selecting an atom it already holds, and the other large fits may arise the
  same way. A later copy's pivot, twice the machine epsilon, passes the
  check meant to stop dependent atoms, and a solve that includes the copies
  is close to singular. Because each atom's row of the factor was computed
  against a different set of atoms, the error can reach atoms that do not
  overlap the copies, as in case B. The output keeps one value per atom.
- The two fits the carry stored with those amplitudes are probably spikes of
  normal size: in both cases the atom's amplitude was about 1 before the
  blow-up solve, and with the change it is 1.40 (A) and 0.89 (B).
- Few neighbours of large fits are accepted, but setting the large fits to
  their median barely changes how many fits the carry accepts, so the
  neighbours' low share is probably not caused by the large amplitudes
  themselves.
- The harm is in the templates. All five template changes over 0.3 in the
  two recordings come from large fits in the update's snippets. Unit 2001 of
  TTM-003-48H-2 has no accepted fits in the last 29 h of the recording, and
  main fits as unit 2000 most of the fits the guarded run accepts for it
  ("The guarded run").
- Every window holds large fits, so other templates may have changed by less
  than 0.3 the same way. In the five replayed windows, two other templates
  came out 0.28 and 0.12 from the replay with large fits set to the median
  ("The guard"). The guarded run's changes are under 0.1 where main's are
  0.1 to 0.3 for units 2001, 38, 2006 and 2015.
- With the guard, no template changes over 0.3. On TT4 to TT9, TT11 and
  TT12 each unit's accepted total over the recording differs between the
  runs by 2 % or less. After main's one change over 0.3 on these tetrodes
  (unit 33, window 29), main has 11 % fewer of unit 33's accepted fits over
  the next 5.5 h.
- On TT10 the guard's changes to the bank, about 3 % of each template, put
  a re-seed cluster on the other side of the 0.8 threshold, and the
  guarded run tracks from window 13 (6.5 h) a unit that main adds only
  from window 61 (30.5 h), judging by the fits the two units share from
  window 61 on. Its excess of coincidences with unit 19 at lags up to 1 ms
  would come from synchronous firing or from the same events fit with both
  templates, so it does not show whether the unit is part of unit 19.
  Which TT10 sorting is right was not tested.
- The TT2 units that hold most of the fits the two runs share out
  differently (2, 2000 and 2001, and main's 2005 and 2009) follow the
  acquisition clock, on a tetrode where no spikes were seen live in
  TTM-003-48H. If TT2 has not moved since, main's loss of unit 2001
  probably costs no neuron.
- A guard that resets 53 to 409 fits per window leaves the runs disagreeing
  on 0.7 % to 14.6 % of main's accepted fits per unit on TT4 to TT9, TT11
  and TT12 (6.3 % pooled), mostly fits that one run accepts and the other
  does not. In window 0, with the same bank, the share is under 0.001 %, so
  the carry's admission depends on template differences of a few percent.
- Skipping atoms already selected removes the large amplitudes in both
  chunks but changes other fits of the chunk too; which output is closer to
  the traces was not measured.
- With the fix, the matcher gives no amplitude over 150 on TTM-003-48H-2,
  and the guard resets 875 fits over the recording. With the guard, the
  stock and fixed matchers give equally stable banks.
- The stock matcher's shortfall of fits late in the 1 s chunks is gone with
  the fix. The fix also stops passes ending early (a pivot at or below the
  float32 epsilon ends a stock pass, "Terms"); whether that causes the
  shortfall, and why the shortfall grows through the chunk, was not tested.
- Most of locomp's 4.7 M more accepted fits may not be spikes of the unit
  they are assigned to. On the two hybrids, 70 and 75 % of the fits the fix
  adds to the known units are false, mostly on units whose accepted fits
  were already 56 % to 92 % true. Locomp's excess of short intervals between spikes,
  falling from 17 % at 1.5 ms to 1 % at 50 to 100 ms, looks like the
  hybrid's excess of false fits at short intervals more than its excess of
  true ones, though the two measure intervals differently (consecutive
  spikes in a sorting, against each fit's nearest other accepted fit) and
  the comparison is only qualitative.
- Locomp's extra fits are mostly events that main fitted too: main has a
  fit within 0.3 ms at 96 to 98 % of them, of the same unit at 76 to 94 %.
  They score just above the snr and cosine thresholds. In the example
  panels they look like dips of the template's shape about the size of the
  noise's other fluctuations, and the low-snr shared panels look much the
  same. The fits main accepts and locomp does not are of the same kind. So
  the fix shifts the balance of these borderline fits toward acceptance
  rather than finding a new kind of spike. Why locomp accepts more of them
  is not established: fits of both classes score lower in the other run's
  model, as selecting fits that pass in their own run would make them. If
  the hybrid's true share for such fits carries over, about one in five of
  locomp's extra fits is a spike of its unit, about the same share as of
  main's extra fits.
- On TTM-003-48H the fix with the guard behaves as on TTM-003-48H-2 in
  window 0 and in the chunk shortfall, with a larger excess of accepted
  fits (6.2 %) and of short intervals. Where the tetrodes on even-numbered
  channels become louder together, the fixed matcher seems to keep fitting
  the event: it makes twice main's fits there, most of them over 10 and
  reset by the guard, and takes up to seven times as long. Both runs' fits
  over 10 and bad-period rejections concentrate in those windows. Since
  TTM-003-48H's two runs differ in more than the matcher, which of their
  differences after window 0 the fix causes was not separated.
- TTM-003-48H's locomp unit 2006 (TT9) probably no longer follows one
  neuron after about window 57: its template moves toward a mix of units
  23 and 24, and most of its fits are fits main did not accept. A weak
  re-seeded unit whose template is updated in every window can drift this
  way. Locomp updates it from window 55 on and main in 7 windows, so the
  extra borderline fits may have pushed this one into updating.
