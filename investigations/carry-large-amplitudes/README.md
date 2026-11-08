---
title: Carry fits with very large amplitudes
updated: 2026-11-07
---

# Carry fits with very large amplitudes

Some of the carry's fits have a fitted amplitude far above their unit's
usual one, up to about 10^10 times its median. This asks where those
amplitudes come from, how many fits have them, and what they change in the
carry's other fits and in its templates.

The sortings are the final ones of TTM-003's two 48 h recordings, the same
as in `investigations/amplitudes-in-overlaps/`: TTM-003-48H (session
`2026-10-20_09-02-12`) and TTM-003-48H-2 (session `2026-11-03_09-01-38`),
each in `sortings_carry/main` of its session directory. The recordings are
sampled at 30 kHz.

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
  outputs).

`census.py`'s per-fit outputs are not kept (the neighbours of the large fits
of TTM-003-48H alone take 953 MB).

## Terms

- The carry, its fits, accepted fits, the fitted amplitude (1 is the
  template's size; the stored `a`, which in these sortings, made before the
  carry's amplitude guard, is the matcher's amplitude), the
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
  TTM-003-48H-2 has no accepted fits in the last 29 h of the recording;
  whether its spikes there went to unit 2003 or to no unit was not tested.
- Every window holds large fits, so other templates may have changed by less
  than 0.3 the same way. In the five replayed windows, two other templates
  came out 0.28 and 0.12 from the replay with large fits set to the median
  ("The guard").
- Skipping atoms already selected removes the large amplitudes in both
  chunks but changes other fits of the chunk too; which output is closer to
  the traces was not measured.