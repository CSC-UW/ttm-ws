---
title: A slow noise level for the carry's snr floor
updated: 2026-12-25
---

# A slow noise level for the carry's snr floor

## Setting

The carry (`docs/sorting_pipeline.md`, step 5) matches each 1800 s window of a
recording with circus-omp and admits a fit only if, among other rules (step 5.3),
its snr is 4.5 or more. The snr is the projection of the fit's snippet, with its
neighbours' fits subtracted, on the unit-norm template, over the unit's noise sigma.
Sigma is measured once per window. It is the MAD noise (MAD / 0.6745) of the
whitened traces projected on the unit-norm template, over six 10 s blocks spread
evenly through the window, spikes included (`window_noise` in `ttm.carry`).

`main` is TTM-003-48H's production sort (`<session>/sortings_carry/main`, promoted
on 2026-12-17). A fit there needs a projection of 4.5 times sigma, and this note
calls that threshold `main`'s floor.

The study `investigations/ttm-noise-timescales` in rand-rem-ws, a workspace that
uses these sorts, measured sigma on 2 s pieces every 10 s of TTM-003-48H and
TTM-003-48H-2, against the hand-scored hypnograms (`subjects/ttm-003/README.md`,
"Hypnograms"). On TT4 to TT12, the median unit's sigma relative to its NREM level is:
- 1.25 times as large in REM on TTM-003-48H, and 1.31 times on TTM-003-48H-2;
- 1.27 and 1.32 times in spontaneous wake;
- 1.42 and 1.51 times during the 5 h sleep deprivation with novel objects in each
  recording (windows 48 to 57 on TTM-003-48H).

Fitted to the NREM pieces alone, sigma's slow part has a range of 1.13 and 1.15
times over the 48 h (the median over units). A window's sigma, and so `main`'s floor,
follows the states its six blocks fall in.

From these measurements that study made a factor per window and tetrode, without
the hypnogram.
- For each tetrode, it split the units' log sigma every 10 s into a per-unit offset
  and a time course the units share.
- The slow level of the shared course at a window is its 10th percentile over the
  12 h centred on the window. It is raised by the median, over the whole recording,
  of the course minus that running percentile, so that it sits at a unit's typical
  sigma.
- For each unit, the slow level plus the unit's offset gives a slow sigma, and the
  ratio of that to the unit's sigma in the window is taken. The factor is the median
  of that ratio over the tetrode's units.

The slow floor is 4.5 times sigma times the factor. On TTM-003-48H the factor's
median over windows and all 16 tetrodes is 0.996. Its range is 0.70 (TT1 in the
deprivation, window 53) to 1.35 (TT8 in the recovery sleep after it, window 60). On
TT4 to TT12 the median is 1.006 and the range 0.76 to 1.35.

The rand-rem-ws study also replayed admission on `main`'s saved fits at the slow
floor (rand-rem-ws dea5499). It compared the sorted rates with threshold crossings:
negative crossings of 300 to 6000 Hz traces at a fixed multiple of one MAD per
channel, held over the whole recording. The replay moves the ratios of sorted spike
rates between states toward those of the crossings.

Two questions are asked here.
1. How many fits does each floor admit, in each state, on traces that keep the
   noise's spectrum but carry no spike of the template's shape?
2. What does the factor do in a real carry, where it also changes the template
   updates, retirements and re-seeds that follow?

## Fits on surrogates by state

`pick_pieces.py` took one 60 s piece in each of eight windows of TTM-003-48H. Each
piece is the first in its window to lie inside one scored bout of the chosen state,
5 s or more from the bout's ends. It also lies 5 s or more from laser pulses (onset
to offset plus 1 s) and from TT4 to TT12's bad periods (`results/pieces_48h.csv`).
Each piece has a kind, its scored state with wake split by period:
- the deprivation (scored wake) in windows 50 and 53;
- spontaneous wake (wake outside the deprivation) in windows 28 and 87;
- NREM in windows 12 and 59;
- REM in windows 11 and 64, the windows with the most REM (14 and 12 %).

`surrogate_fits.py` works on each tetrode TT4 to TT12 with the units `main` did not
retire in that window (`matched` in the run's `carry/bankin_wNN.npz`) and their
templates. It runs circus-omp as the carry runs it (step 5.2), with the lower
amplitude bound taken from the sigma of the floor being tested: `main`'s sigma, or
that times the factor. Then come `spike_scores` and `admit`. It does so at `main`'s
floor and at the slow floor, on three versions of each piece:
- the original traces ("native");
- the traces times -1 ("negated"), which have the native MAD;
- a phase surrogate (one random draw per piece and tetrode), which keeps each
  channel's power spectrum and the cross-spectra, and so the projection's variance
  including the spikes' share of it, but breaks the spikes' shapes.

Admission's relative floor (step 5.3) requires a fit's amplitude to be at least 0.5
times the median amplitude of the unit's lead spikes (fits that pass the other rules
with none of the unit's in the 10 ms before) in the whole window. That
reference is taken from `main`'s saved fits of the window, with each fit's snr
against the sigma of the floor being tested, not from the 60 s piece. Replaying
admission with these references on `main`'s saved fits of the eight whole windows
reproduces every saved outcome: 0 of 62.3 M differ (`results/check_48h.txt`). At
`main`'s floor, the native pieces give 0 to 4 fewer fits and 0 to 2 fewer accepted
fits than `main` saved in the same 60 s, out of 138,000 to 267,000 and 28,000 to
56,000 (`results/piece_agreement_48h.csv`). At the slow floor the references are an
approximation, because a carry at that floor would match with other bounds and
templates.

The table gives accepted fits per tetrode-second, at `main`'s floor and at the slow
floor in that order (`results/surrogates_48h_summary.csv`). Each figure is the
accepted fits of all units on TT4 to TT12 in both pieces of the kind, divided by
9 tetrodes × 2 pieces × 60 s = 1080 tetrode-seconds.

| kind | native | negated | phase |
| --- | --- | --- | --- |
| NREM | 63.6, 55.3 | 21.7, 16.4 | 7.8, 3.7 |
| REM | 92.3, 79.9 | 30.6, 22.2 | 29.6, 16.8 |
| spontaneous wake | 55.5, 74.0 | 11.8, 21.0 | 2.8, 10.6 |
| deprivation | 61.0, 90.8 | 12.2, 27.5 | 3.4, 22.4 |

From `main`'s floor to the slow floor, both pieces of each kind change in the same
direction on all three versions, by different amounts. In REM, for example, window
11's phase surrogate goes from 18.9 to 17.6 per tetrode-second and window 64's from
40.3 to 16.1 (`results/surrogates_48h.csv`). Each phase surrogate is one draw; the
spread between draws was not measured.

The surrogates' admissions do not count false fits in the native traces, where real
spikes take some of the fits. Nor are the negated traces free of spikes: they hold
other cells' spikes upside down.

A unit's effective floor on a piece is the floor in units of the piece's own noise:
4.5 times the sigma that admission uses (`main`'s or the slow floor's), over the
unit's sigma measured the same way on that piece (`effective_bar.py`,
`results/effective_bar_48h.csv`). Median effective floor on the native pieces (two
per kind; the ten per kind of "Templates from other tetrodes" give other medians for
spontaneous wake and NREM):

| kind | `main`'s floor | slow floor |
| --- | --- | --- |
| NREM | 4.95 | 5.41 |
| REM | 3.67 | 4.01 |
| spontaneous wake | 4.59 | 4.03 |
| deprivation | 4.44 | 3.80 |

The REM pieces sit low at `main`'s floor because their windows' noise blocks fall
mostly in NREM, where sigma is lower. Five of window 64's six blocks are NREM and one
is wake, and its median effective floor is 3.53. Window 11 has two REM, three NREM
and one wake block, and its median is 3.93.

The phase surrogate's own sigma is higher than the native piece's. The median ratio
is 1.38 in NREM, 1.21 in REM, 1.18 in spontaneous wake and 1.16 in the deprivation.
The ratio equals the native projection's standard deviation over its MAD noise (the
same medians to two decimals). The phase surrogate keeps the projection's standard
deviation, and its own standard deviation equals its MAD noise (median ratio 1.00 in
every kind). The native traces therefore have heavier tails than Gaussian noise of
the same power, most of all in NREM, and the phase surrogate spreads that power
evenly over time.

Against the surrogate's own sigma, the phase surrogate's accepted fits per
unit-second (one unit over one second of piece), pooling both floors, at effective
floors in:
- [3.0, 3.5): 2.3 to 3.0 across the four kinds;
- [3.5, 4.0): 0.64 to 0.90;
- [4.0, 4.5): 0.08 to 0.16 (REM from 4 unit-pieces);
- [4.5, 5.0): 0.008 (NREM only, 10 unit-pieces).

Below 3.0, a bin open at the bottom, they range from 5.2 to 11.8. Against the native
piece's sigma, by contrast, NREM's phase surrogates still admit 0.62 and 1.56 per
unit-second between 5.0 and 5.5 and above 5.5. Spontaneous wake's and the
deprivation's admit 0.47 and 0.32 between 4.5 and 5.0.

So the phase surrogate behaves like Gaussian noise of each piece's power: its
standard deviation equals its MAD noise, and a floor admits it at a rate close to a
function of the floor in that noise's own units, whatever the state. Its differences
between states in the first table come from where each floor sits against each
state's noise, and from how heavy each state's native tails are. Conjecture: it
overstates admissions on native noise most in NREM, where the tails are heaviest;
these surrogates cannot measure that.

At `main`'s floor the phase surrogate admits 29.6 fits per tetrode-second on the REM
pieces, against 2.8 in spontaneous wake and 3.4 in the deprivation. Conjecture:
false fits at `main`'s low effective floor in REM add to the sorted REM rate. That
would fit the sorted REM over spontaneous wake rate ratio being +0.28 in log2
against the crossings' −0.04 (rand-rem-ws dea5499). The surrogates cannot test it,
since they do not count false fits in the native traces.

The slow floor raises the median effective floor in REM (3.67 to 4.01) and NREM
(4.95 to 5.41), and lowers it in spontaneous wake (4.59 to 4.03) and the deprivation
(4.44 to 3.80). In the deprivation it admits 22.4 phase-surrogate fits per
tetrode-second against `main`'s 3.4, and 27.5 negated against 12.2. Accepted fits on
the native traces rise by 29.8 per tetrode-second (61.0 to 90.8). The surrogates
cannot say how much of that rise is false. In rand-rem-ws's replay at the slow
floor, the share of the deprivation's crossings at 5 to 5.5 times the fixed level
with a sorted spike within 0.5 ms rose from 0.38 to 0.58.

## The real carry

`<session>/sortings_carry/noisescale_slow12h` is a carry of TTM-003-48H on `main`'s
binary, whitening, seed bank and the MountainSort5 sorts of `main`'s re-seeds (step
6). Its sigma is multiplied by the factor table (`ttm-sort carry --noise-scale`,
ttm-ws 1b1f482). The table is rand-rem-ws's `results/scale_table_TTM-003-48H.csv`,
copied into the run as `noise_scale.csv`. All other parameters, the pulse table and
the bad periods are `main`'s. It ran from 2026-12-18 at 22:25 CST to 2026-12-19 at
09:57, and its analyzer stage on 2026-12-21. It holds 134.37 M spikes of 103 units,
against `main`'s 130.41 M of 102.

rand-rem-ws c0120a1 (`investigations/ttm-noise-timescales/realrun.py`) compares the
run with `main` and with its replay of admission on `main`'s saved fits at the slow
floor. In all 96 windows each unit's sigma in the run is its window noise, measured
as `main`'s is, times its tetrode's factor (8,211 unit-windows, largest difference
2.2e-16). By their bank templates, 102 of the run's 103 units map onto units of
`main`, one onto each of the 43 units that study keeps for its analyses
(`unit_table_kept` there, a filter on isolation and on each state's rate). On TT4 to
TT12 `main` accepts 108.27 M spikes, the replay 110.21 M and the run 111.22 M. In
that study's terms:
- the share of the crossings at 5 to 5.5 times the fixed level with a sorted spike
  within 0.5 ms is 0.73, 0.74, 0.64 and 0.38 in NREM, REM, spontaneous wake and the
  deprivation in `main`, 0.71, 0.71, 0.67 and 0.58 in the replay, and 0.70, 0.70,
  0.67 and 0.62 in the run;
- in log2, the kept units' summed rate in REM over spontaneous wake is +0.28 in
  `main`, +0.11 in the replay and +0.06 in the run, against −0.04 for the crossings
  at 5 times; in the deprivation over spontaneous wake it is −0.27, +0.08 and +0.18,
  against +0.25;
- the kept units together fire 545 spikes per second in the deprivation in `main`
  and 786 in the run, and 672 and 704 in spontaneous wake.

`compare_cleaned.py` (`../periodic-signals`) matches the two runs' unit spikes: a
spike is in a unit of the other run when one of that unit's spikes is within 5
samples of it, at the lag that best aligns the two units, and "in none of its units"
counts the multi-unit unit as one of them (`results/carry_vs_main_48h_*.csv`, and
`results/carry_48h_summary.csv` from `replicate_summary.py`). On TT4 to TT12 the run
has 2.7 % more unit spikes than `main`; 8.1 % of `main`'s are in none of the run's
units and 10.4 % of the run's in none of `main`'s. `dither_full` is a whole-session
sort of the binary that `main_pre_2026-12-16` (the run named `main` before
2026-12-17) was sorted from, read with 1 count of dither; `main` and this run use
the same binary. Against `main_pre_2026-12-16`, these figures are −0.7 %, 7.3 % and
6.8 % for `dither_full` (`../periodic-signals/README.md`). That sort ran its own
seed and re-seed sorts, which this run takes from `main`. On TT4 to TT12, 42 of
`main`'s 46 units have a best match in the run with −3.6 to +9.4 % of their spikes.
TT9's units 27 and 30, whose snr in `main`'s analyzer (the template's peak over the
channel's noise) is 4.0 and 3.1, gain 12 and 22 %. On TT4 to TT12, three of `main`'s
units and five of the run's keep under 0.8 of their spikes in the other's units,
against six and four for `dither_full`.

Two units of `main` added at the re-seed after window 36, TT4's 2023 and TT9's 2024,
have 792 and 668 spikes and no spike in 46 and 47 of their 59 windows. In the run
they are 2022 and 2023, with 129,048 and 46,928 spikes and no spike in 19 and 12
windows. 30 and 21 % of those spikes are in `main`'s unit 9 on TT4 and unit 29 on
TT9, and 31 and 50 % in none of `main`'s units. 65 and 53 % of them fall in windows
87 to 95, where the factor on TT4 and TT9 is 0.86 to 1.07, and 4 and 1 % in the
deprivation; how the run came to them was not traced.

In the deprivation the spikes the run adds correlate across tetrodes. In
rand-rem-ws's terms, the mean r of 100 ms counts over pairs of units on different
tetrodes is 0.070 in `main`, 0.082 in the replay and 0.094 in the run, and with
local snr (each fit's snr against the noise of its own 10 s piece) of 5.5 or more
0.051, 0.052 and 0.055. Two readings were open there: small real spikes of a cortex
that synchronizes during the deprivation's exploration, or false fits on a
background that moves together on all tetrodes.

`cross_tetrode.py` takes the spikes of the units on TT4 to TT12 that `ttm-sort
periodic` does not flag (it flags none there) and splits them into those both runs
have (a spike of the other run's units on the same tetrode within 5 samples), those
only the run has and those only `main` has (`results/cross_tetrode_48h_r.csv`,
`results/cross_tetrode_48h_ccg.csv`). In the deprivation's 17,906 s of scored wake
`main` has 9.71 M spikes and the run 14.02 M; 4.35 M are the run's alone and 0.20 M
`main`'s alone. The cross-correlograms, summed over the 36 pairs of tetrodes and
taken over chance, have no peak in the 0.2 ms bin around zero lag: in 19 of the 20
sets and states that bin is 0.04 to 0.16 below the mean of its neighbours from 0.1
to 0.5 ms, and in the other 0.007 above. In the deprivation the run's spikes alone
are at 1.19 times chance from 0.1 to 1 ms, 1.16 from 1 to 2 ms and 1.12 from 20 to
50 ms, and the shared spikes at 1.19, 1.15 and 1.11. So the added spikes have the
shared spikes' small excess at lags under 2 ms and no more, and beyond it rise and
fall together across tetrodes over more than 50 ms. Conjecture: a transient fitted
on all tetrodes would give the added spikes a larger excess within about 1 ms of
zero lag than the shared spikes have.

`surrogate_fits.py` ran with `--traces native negated --times` on a 60 s piece of
each deprivation window (48 to 57) and of ten windows of spontaneous wake (3, 10,
16, 22, 28, 34, 64, 72, 80 and 87), chosen as above (`results/wake_pieces_48h.csv`).
`wake_coincidence.py` counts each tetrode's accepted fits in 20 and 100 ms bins,
takes out each piece's mean, and gives the mean over the 36 pairs of TT4 to TT12 of
the counts' r (`results/wake_coincidence_48h.csv`). The added fits are those
accepted at the slow floor with no fit accepted at `main`'s floor on the same
tetrode within 5 samples. At `main`'s floor the native pieces give `main`'s spikes
back: 58.79 fits per tetrode-second in the deprivation against `main`'s 58.80 spikes
there, with the same r. The added fits come close to the run's spikes alone: 25.1
per tetrode-second against 26.4, at r 0.047 and 0.051 in 20 ms bins and 0.159 and
0.169 in 100 ms bins.

In the deprivation pieces, fits per tetrode-second and r over pairs of tetrodes:

| fits | per tetrode-second | r, 20 ms | r, 100 ms |
| --- | --- | --- | --- |
| native, `main`'s floor | 58.8 | 0.099 | 0.226 |
| native, slow floor | 83.9 | 0.132 | 0.290 |
| native, added | 25.1 | 0.047 | 0.159 |
| negated, `main`'s floor | 11.4 | 0.071 | 0.188 |
| negated, slow floor | 23.8 | 0.104 | 0.257 |
| negated, added | 13.2 | 0.060 | 0.182 |

The standard errors over pairs are 0.004 to 0.017, but they treat the 36 pairs as
independent, and pairs share tetrodes, so they understate the uncertainty. On the
negated traces the slow floor adds 13.2 fits per tetrode-second, about half as many
as on the native traces, and they correlate across tetrodes at least as much as the
native traces' added fits (0.060 against 0.047 in 20 ms bins, 0.182 against 0.159 in
100 ms bins). In the spontaneous wake pieces it adds 6.5 on the native traces and
3.9 on the negated, at r 0.032 in 20 ms bins for both and 0.118 and 0.110 in 100 ms
bins. A fit on a negated trace is not a spike of its template's sign, but the
negated traces hold every cell's spikes upside down, the units' own included. Fits
that are not the units' spikes therefore correlate across tetrodes at least as much
as the added spikes do, and that correlation is no evidence that the added spikes
are the units' spikes. Whether what drives it is cells firing together, present
inverted in the negated traces, or a background of another origin, these pieces do
not say. Conjecture: if the negated traces' added fits count the false ones among
the native traces' added fits, about half of the deprivation's added spikes are
false. Read the same way, the negated traces' 11.4 fits per tetrode-second at
`main`'s floor, against 58.8 on the native traces, would make a fifth of `main`'s
spikes in the deprivation false.

So in a real carry the factor moves the share of crossings with a sorted spike the
same way as the replay, as far or further in each state, and the two rate ratios
above further toward the crossings'. On TT4 to TT12 it leaves more of each run's
unit spikes outside the other's units than two sorts of one binary do (8.1 and 10.4
% against 7.3 and 6.8 %), most on TT9 and in the two re-seed units above, while
fewer units keep under 0.8 (three and five against six and four). In the deprivation
it adds 44 % to TT4 to TT12's unit spikes, and their correlation across tetrodes
does not say whether they are the units' spikes. The defaults are unchanged.

## Templates from other tetrodes

A template of a unit on another tetrode, put on a tetrode's channels, is the
template of none of that tetrode's units, and its fits are not fits of those units.
Those of its fits with no accepted fit of the units nearby may be spikes of cells
that none of the units hold, spikes of the units' cells that the units' own fits
missed, or no spike. Unlike the surrogates above, this control keeps the native
traces and changes the template.

`pick_pieces.py` took ten 60 s pieces of each kind, chosen as above. The deprivation
and spontaneous wake pieces are those of the previous section. The NREM pieces are
in windows 3, 10, 16, 22, 34, 41, 64, 72, 80 and 90, and the REM pieces in windows
4, 11, 18, 27, 38, 42, 64, 71, 79 and 86 (`results/sleep_pieces_48h.csv`; all 40 are
in `results/state_pieces_48h.csv`). Windows 3, 10, 16, 22, 34, 72 and 80 each hold
an NREM and a spontaneous wake piece, and window 64 one piece each of NREM, REM and
spontaneous wake, so the 40 pieces lie in 31 windows.

`foreign_fits.py` gives each of TT4 to TT12 three donors, units of `main` on other
tetrodes that `ttm-sort periodic` does not flag (`results/foreign_48h_donors.csv`).
A unit's cosine to a tetrode in a window is its largest cosine, over shifts, to the
templates of the tetrode's units matched there, with the unit's channels put on the
tetrode's in order (below). Over the 31 windows, one donor's median cosine is under
0.5, one's is 0.5 to 0.65 and one's 0.65 to 0.8. Within each of these bands the
donor is the unit matched in the most of those windows, drawn at random among ties.
21 of the 27 donors were drawn from 2 to 18 units matched in all 31 windows, and the
spread between draws was not measured. In individual windows the cosines range from
0.32 to 0.87 for the lowest band's donors and from 0.57 to 0.92 for the highest
band's. TT6's donor in the lowest band is matched in 27 of the 31 windows and TT11's
in 25, so a piece has 26 or 27 donors.

In each window a donor's template is its template in that window, with its channels
put on the recipient tetrode's in order, scaled to the median norm of the tetrode's
templates there. Its sigma is measured over the whole window as the carry measures a
unit's. For the tetrode's own units that measure gives the saved sigma to within a
relative 5.5e-7. A donor's reference for the relative floor is 1, so a fit of it
needs an amplitude of 0.5 or more. Of the donors' fits that pass the snr and shape
floors, over all pieces at both floors, the relative floor rejects 0.1 % and the
1.5 ms refractory rule of step 5.3 rejects 1.3 %.

Each piece is matched with the tetrode's units alone and with the donors added, at
`main`'s floor and at the slow floor, as `surrogate_fits.py` matches. With the units
alone, on the 20 wake pieces' native traces, it gives the same fits with the same
outcomes as `surrogate_fits.py`. A donor's accepted fit is held when the units,
matched alone, have an accepted fit within 5 samples of it on the tetrode at the same
floor, and new otherwise. `foreign_summary.py` gives each piece's rates
(`results/foreign_48h_pieces.csv`) and the median and quartiles of each rate over
the ten pieces of a kind (`results/foreign_48h_states.csv`). The donors' rates are
per template-second (one donor on one tetrode over one second of piece), and the
units' per unit-second, each over all of TT4 to TT12.

Medians over the ten pieces of each kind, with the 25th to 75th percentiles in
parentheses. The units' accepted fits are those of the units matched alone.

| kind | donors' new fits, `main`'s floor | donors' new fits, slow floor | units' accepted fits, `main`'s floor | units' accepted fits, slow floor |
| --- | --- | --- | --- | --- |
| NREM | 0.67 (0.52 to 0.71) | 0.62 (0.53 to 0.66) | 13.7 (13.1 to 15.1) | 13.4 (12.8 to 14.4) |
| REM | 1.03 (0.90 to 1.24) | 0.77 (0.68 to 0.82) | 19.8 (18.8 to 21.1) | 17.1 (16.4 to 18.8) |
| spontaneous wake | 0.76 (0.52 to 0.81) | 0.64 (0.56 to 0.67) | 16.6 (13.7 to 18.6) | 15.9 (14.6 to 17.0) |
| deprivation | 0.37 (0.33 to 0.40) | 0.79 (0.76 to 0.85) | 11.9 (11.2 to 13.4) | 17.6 (16.1 to 18.3) |

The kinds' medians of the donors' new fits differ by up to 2.8 times at `main`'s
floor (REM over the deprivation) and by up to 1.27 times at the slow floor (the
deprivation over NREM). REM's are 1.35 times spontaneous wake's at `main`'s floor and
1.21 times at the slow floor. Taken piece by piece over the units' rate, a donor's
new fits are 3.0 % of a unit's accepted fits in the deprivation, 4.5 % in NREM,
5.1 % in REM and 4.2 % in spontaneous wake at `main`'s floor, and 4.6, 4.5, 4.3 and
4.0 % at the slow floor (medians over pieces).

The median floor in units of each piece's own noise, measured as the effective floor
above (the median over a piece's units, then over the pieces), is:
- 5.10 at `main`'s floor and 5.11 at the slow floor in NREM;
- 3.78 and 4.02 in REM;
- 3.99 and 4.10 in spontaneous wake;
- 4.47 and 3.94 in the deprivation.

The two spontaneous wake pieces of "Fits on surrogates by state", in windows 28 and
87, are the two of the ten with the highest floor in their own noise at `main`'s
floor (4.60 and 4.59). Over all ten, the slow floor raises spontaneous wake's median
a little (3.99 to 4.10), where it lowered the two pieces' (4.59 to 4.03). It leaves
NREM's nearly unchanged (5.10 to 5.11), where it raised that section's two NREM
pieces (4.95 to 5.41), which are not among the ten.

Across the 40 pieces at `main`'s floor, the donors' new fits per template-second
have a Spearman correlation of −0.71 with the floor in the piece's noise and of 0.92
with the units' accepted fits per unit-second, and the floor and the units' fits
correlate at −0.83. The REM, spontaneous wake and deprivation pieces lie near one
curve at each floor: a straight line fitted to the natural logarithm of those 30
pieces' donors' new fits against the floor in the piece's noise leaves residuals
with a standard deviation of 0.10 to 0.11, and the three kinds' median residuals put
them at 0.97 to 1.05 times the curve. At `main`'s floor the curve puts REM's donors'
new fits at 1.34 times spontaneous wake's from their floors in their own noise (3.78
against 3.99), and they are 1.35 times. At the slow floor it gives 1.09, against
1.21. A line on the logarithm of the units' accepted fits per unit-second fits the
same 30 pieces about as well at the slow floor (residual standard deviation 0.098
against the floor's 0.104), and less well at `main`'s floor (0.161 against 0.107).
NREM's pieces lie a median 3.7 times over the curve at `main`'s floor and 2.4 times
at the slow floor, but beyond the floors the curve was fitted on (3.46 to 4.86 at
`main`'s floor, 3.46 to 4.30 at the slow floor), except three NREM pieces at
`main`'s floor. Those three, in windows 3, 16 and 64, at 4.37 to 4.79 times their
noise, give 0.69 to 1.26 new fits per template-second, against 0.24 to 0.43 for the
deprivation's ten pieces at 4.32 to 4.86 and 0.31 to 0.48 for spontaneous wake's in
windows 28, 72 and 87 at 4.36 to 4.60. They also have more of the units' fits (15.3
to 17.1 per unit-second, against 10.0 to 14.1 in the deprivation and 11.3 to 12.9 in
those spontaneous wake pieces). Conjecture: the heavier tails of NREM's native
traces, found on the two NREM pieces of "Fits on surrogates by state", and the
higher rates make the difference.

At `main`'s floor the highest band's donors give 2.5 to 4.2 times as many new fits
per template-second as the lowest band's (piece by piece, medians over the pieces of
each kind). 41 to 45 % of the donors' accepted fits are held, and with the donors
added the units accept 2.7 to 3.9 % fewer fits than alone.

By the donor's cosine to the tetrode in each window, pooled over the donor-pieces
(one donor in one piece) of each kind (`results/foreign_48h_cos.csv`), new fits per
template-second at `main`'s floor are 0.09 to 0.60 under 0.5, and 1.25 to 2.16 from
0.8 to 0.95 in NREM, REM and spontaneous wake (75 donor-pieces; the deprivation has
none over 0.8). Those are 8 to 11 % of the units' median accepted fits per
unit-second at `main`'s floor in the same kind (13.7 to 19.8). The rise is not
steady: the bin from 0.85 to 0.95 is no higher than that from 0.8 to 0.85 in any of
the three kinds (10 or 11 donor-pieces in each), and the bin from 0.7 to 0.8 is
lower than that from 0.6 to 0.7 in NREM, REM and the deprivation. So the trend
cannot be followed toward a unit's own shape. Conjecture: a donor closer to a unit
than about 0.9 would also start to take that unit's spikes.

The donors' new fits include fits the donors also had at `main`'s floor, so they are
set beside the units' added fits through the donors' added fits. The units' added
fits are those accepted at the slow floor with no fit of the units accepted at
`main`'s floor within 5 samples on the tetrode. The donors' added fits are their new
fits at the slow floor with no fit of the donors or the units accepted at `main`'s
floor within 5 samples in the run with the donors (`results/foreign_48h_added.csv`
and `results/foreign_48h_snr.csv`, pooled over the pieces of each kind). Against the
slow floor's sigma, `main`'s floor is an snr of 4.5 over the factor of the fit's
window and tetrode: 5.4 at 0.84, the median factor of the deprivation's added fits.
In the deprivation 0.83 of the units' added fits and 0.82 of the donors' score under
`main`'s floor, each against its own factor. The units' added fits score a little
higher than the donors' in every kind. Under snr 5 are 0.53 of the units' and 0.61
of the donors' in the deprivation, 0.68 and 0.75 in NREM, 0.46 and 0.65 in REM, and
0.61 and 0.68 in spontaneous wake. At snr 6 or more are 0.06 and 0.06 in the
deprivation and 0.19 and 0.05 in REM. Where the factor is over 1 the slow floor lies
above `main`'s, so a fit it accepts there has an snr over `main`'s floor. In REM,
with a median factor of 1.08, 0.13 of the units' added fits score under `main`'s
floor. The others were lost at `main`'s floor to another rule of admission, or are
fits that matching at that floor did not make; which of the two was not traced.
Gaussian noise, at each kind's median slow floor in the piece's noise (3.94 to
5.11), would put 0.85 to 0.96 of its values over that floor under snr 5.

In the deprivation, from `main`'s floor to the slow floor, the donors' new fits rise
by a median 0.45 per template-second (0.40 to 0.47) and the highest band's by 0.78
(0.73 to 0.83). The units add 5.34 fits per unit-second (4.52 to 5.66) and drop 0.14
per unit-second, 1.2 % of their accepted fits at `main`'s floor. In REM the units'
accepted fits fall by a median 2.43 per unit-second (1.15 to 2.69; the medians of
their dropped and added fits are 2.56 and 0.22), and the donors' new fits by 0.32
per template-second (0.14 to 0.45). Piece by piece, the donors' change per
template-second is 9 % of the units' per unit-second in the deprivation (8.5 to 9.1
%) and 14 % in REM (13 to 17 %). Conjecture: if a unit's fits that are not its
cell's spikes came at a donor's rate of new fits, 9 % of the deprivation's added
fits would be false (15 % from the highest band alone), against about half from the
negated traces. In REM, 14 % of the units' net fall at the slow floor would be false
fits, and the rest spikes of the units' cells. At `main`'s floor 3.0 % of the
deprivation's fits would be false, against a fifth. At the shares above, such fits
would move the units' REM over spontaneous wake rate ratio by about 0.01 in log2,
against `main`'s +0.28 and the crossings' −0.04 (rand-rem-ws dea5499). At the shares
of the donors over 0.8 in cosine (pooled, 9.3, 10.7 and 10.0 % in NREM, REM and
spontaneous wake) the ratio would move by about 0.01 as well. Conjecture also: the
donors' figure is low, since the donors of the highest band have 2.5 to 4.2 times
the new fits of the lowest band's, and a unit's own template is likely closer than a
donor's to the events it is fitted on. The negated traces' figure includes fits on
other cells' spikes upside down, which the native traces do not hold. Neither
control counts a unit's false fits on the native traces.

So a template that belongs to none of a tetrode's units has new fits on the native
traces (accepted, with no accepted fit of the units within 5 samples) at rates
within 1.27 times of each other in the four kinds at the slow floor, and at 4.0 to
4.6 % of a unit's rate. At `main`'s floor the kinds' rates differ by 2.8 times and
the share is 3.0 to 5.1 %. Outside NREM, the kinds' rates lie near one curve of the
floor in each piece's own noise at each floor.

## The factors from one sort

The factor table above takes its templates from `main`'s finished carry, each
window's from the bank carried into it, so a new recording would have to be carried
twice. rand-rem-ws 0b0477a made the table again from one sort, that is from the
templates of the seed bank (step 4), which exist before any carry
(`investigations/ttm-noise-timescales/README.md` there, "The table without a first
carry run"). On TT4 to TT12 of TTM-003-48H and TTM-003-48H-2, 864 tetrode-windows
each, the two tables differ by 0.8 % at the median and 3.2 % at the 95th percentile,
and by 5.5 and 7.0 % at most. With each table in turn, that study replayed admission
on the saved fits of each recording's production sort: 1.3 to 2.3 % of the spikes
admitted under one table, by state, are not admitted under the other on TTM-003-48H,
and 2.2 to 3.6 % on TTM-003-48H-2.

`ttm-sort --slow-noise` (e339c08) makes the table from the seed bank before the carry
(`docs/sorting_pipeline.md`, step 5). From that study's saved noise traces its code
gives that study's tables back on both recordings, with a largest relative difference
of 7e-6, the size of the rounding of the saved factors.

The rule takes the 10th percentile of a tetrode's course over 12 h for the noise of
quiet sleep, and has no hypnogram to check that against. Where the 12 h hold too
little sleep, the level rises on all tetrodes together. `sleepless_span.py` measures
that on the same traces, by leaving out every piece not scored as wake in part of the
recording and making the table again (`results/sleepless_span_*.csv`). The range below
is how far the slow level moves on all tetrodes together: each tetrode's log level
minus its median over the windows, the median of these over the 16 tetrodes, and the
largest of that over the windows minus the smallest. The rise is the largest rise of
a window's factor over the factor from the whole recording, the median over the
tetrodes. Both are in natural log. The deprivation (hours 24 to 29) holds 0.03 h of
sleep on TTM-003-48H and 0.01 h on TTM-003-48H-2, so with hours 18 to 24 left out
there are about 11 h with almost none.

| sleep left out | range, 48H | range, 48H-2 | rise, 48H | rise, 48H-2 |
| --- | --- | --- | --- | --- |
| none | 0.080 | 0.078 | | |
| hours 6 to 12 | 0.072 | 0.078 | 0.039 | 0.041 |
| hours 10 to 16 | 0.081 | 0.077 | 0.022 | 0.020 |
| hours 32 to 38 | 0.077 | 0.082 | 0.033 | 0.036 |
| hours 34 to 40 | 0.083 | 0.082 | 0.026 | 0.015 |
| hours 30 to 36 | 0.133 | 0.094 | 0.084 | 0.068 |
| hours 6 to 16 | 0.087 | 0.098 | 0.068 | 0.063 |
| hours 6 to 18 | 0.130 | 0.129 | 0.115 | 0.098 |
| hours 32 to 44 | 0.160 | 0.153 | 0.118 | 0.092 |
| hours 18 to 24 | 0.157 | 0.159 | 0.087 | 0.087 |
| hours 12 to 24 | 0.175 | 0.179 | 0.126 | 0.113 |
| hours 36 to 48 | 0.190 | 0.168 | 0.124 | 0.090 |
| hours 0 to 12 | 0.086 | 0.105 | 0.117 | 0.101 |
| the whole recording | 0.092 | 0.102 | 0.129 | 0.158 |

The stage warns where the range is over 0.12. On these two recordings that catches
about 11 h or more without sleep, except in the first 12 h or throughout, where the
factor rises as far without a warning. It misses 10 h without sleep, which raise the
factor by up to 7 %, and 6 h away from the deprivation, which raise it by up to 4 %.
The 6 h that follow the deprivation by an hour (30 to 36) raise it by 7 to 9 % and
are caught on one recording of the two. The bound was set on these two recordings of
one mouse.

## A carry on the factors from one sort

`<session>/sortings_carry/noisescale_seed12h` is a carry of TTM-003-48H-2 with
`--slow-noise` (e339c08), run on 2026-12-25. In this section "the run" is that carry
and `main` is TTM-003-48H-2's production sort (promoted on 2026-12-18). The run
takes `main`'s binary, whitening, seed bank and the MountainSort5 sorts of its
re-seeds, and its pulse table, bad periods and other parameters. Its factors equal
those of rand-rem-ws's `seed_table_TTM-003-48H-2.csv` in all 1,536 rows at the five
decimals saved, and the stage gave no warning. On TT4 to TT12 the factor's median is
1.02 and its range 0.71 to 1.30, and in the windows of the deprivation (48 to 57, as
on TTM-003-48H) its median is 0.83. The run holds 119.05 M spikes and `main`
117.56 M, each of 99 units.

rand-rem-ws 1a3ea9e compares the run with `main` and with the replay of admission on
`main`'s saved fits at the same floor, over the 38 units that study keeps. In log2,
the kept units' summed rate over that in spontaneous wake:

| state | `main` | replay | run | crossings at 5 times |
| --- | --- | --- | --- | --- |
| REM | +0.41 | +0.09 | +0.05 | −0.15 |
| deprivation | −0.39 | +0.14 | +0.22 | +0.22 |

The share of the crossings at 5 to 5.5 times the fixed level with a sorted spike
within 0.5 ms:

| state | `main` | replay | run |
| --- | --- | --- | --- |
| NREM | 0.75 | 0.70 | 0.69 |
| REM | 0.83 | 0.76 | 0.75 |
| spontaneous wake | 0.58 | 0.65 | 0.64 |
| deprivation | 0.31 | 0.62 | 0.65 |

Before the run that study had set how far it could be from the replay and still
count as behaving like it: 0.15 in each log2 ratio and 0.05 in each share (0dda446).
The largest differences are 0.08 and 0.03, so by those limits it behaves like the
replay. That does not say whether the factors from one sort do what those from a
finished carry do: TTM-003-48H has been carried only with the second and
TTM-003-48H-2 only with the first.

`cross_tetrode.py` counts the unit spikes of TT4 to TT12 by scored state, and those
with no spike of the other run's units on the same tetrode within 5 samples
(`results/cross_tetrode_48h2_r.csv`):

| state | `main`, M | run, M | change | share of `main`'s not in the run | share of the run's not in `main` |
| --- | --- | --- | --- | --- | --- |
| NREM | 42.32 | 36.77 | −13.1 % | 15.9 % | 3.6 % |
| REM | 3.91 | 3.25 | −17.1 % | 18.4 % | 2.1 % |
| spontaneous wake | 38.73 | 41.26 | +6.5 % | 8.4 % | 13.9 % |
| deprivation | 7.78 | 12.82 | +64.8 % | 1.3 % | 39.2 % |

On TTM-003-48H the changes from its `main` to `noisescale_slow12h` go the same way
and are smaller: −7.4 % in NREM, −9.3 % in REM, +5.0 % in spontaneous wake and
+44.3 % in the deprivation.

rand-rem-ws 04b22b3 (`investigations/ttm-noise-timescales/sleep_loss.py`) finds two
causes, about equal, for the larger losses in sleep. It takes each `main`'s accepted
spikes on TT4 to TT12 and counts those that the raised floor alone removes, without
those a factor below 1 adds. TTM-003-48H-2's factors are higher in sleep (a mean
over `main`'s spikes of 1.077 in NREM and 1.098 in REM, against 1.059 and 1.068),
and more of its `main`'s spikes lie just above `main`'s floor (18.6 and 18.1 % have
an snr under 5, against 14.2 and 14.2 %). TTM-003-48H-2 loses 13.7 % in NREM and
16.6 % in REM under its own factors and 10.2 and 11.2 % under TTM-003-48H's.
TTM-003-48H loses 7.2 and 8.3 % under its own and 9.6 and 12.1 % under
TTM-003-48H-2's. Making the factors from one sort is not a cause, since those from
the finished carry are higher in sleep on TTM-003-48H-2 (1.083 and 1.105). Why it
has more spikes near the floor is not known.

Over the whole recording the changes by state nearly cancel: by
`compare_cleaned.py`, the run has 1.4 % more unit spikes on TT4 to TT12 than `main`.
11.6 % of `main`'s are in none of the run's units and 12.7 % of the run's in none of
`main`'s (`results/carry_48h2_summary.csv`), against 8.1 and 10.4 % on TTM-003-48H.
Eight units of each keep under 0.8 of their spikes in the other's units, against
three and five there. No binary of TTM-003-48H-2 has been sorted twice over the
whole session, so how much of this two sorts of one binary would show is not known.
Over the first 6 h, four sorts of an earlier `main`'s binary, each seeded from a
copy with its own 1 count of dither, left 4.5 to 7.0 % of that `main`'s unit spikes
in none of their units (`../periodic-signals/README.md`).

In the deprivation the spikes only the run has correlate across tetrodes much as on
TTM-003-48H: the mean r of 20 ms counts over the 36 pairs of TT4 to TT12 is 0.058,
against 0.065 there, and 0.092 for the spikes both runs have. As "The real carry"
says, that is no evidence for or against their being the units' spikes.

TT6 shows both ways the run adds spikes. In the deprivation rand-rem-ws counts 75,
98 and 74 thousand spikes in the run's units 21, 22 and 23, against 28, 37 and 31 in
`main`. The run also has a unit there that `main` lacks, 2026, added at the re-seed
after window 48. Its template then had a cosine of 0.79 to the nearest template of
TT6 (the run's `ttm-sort.log`), just under the 0.8 from which a re-seed leaves a
cluster out (step 6). It has 329,072 spikes, 39 % of them in `main`'s unit 23 and
48 % in none of `main`'s units.

On TT5 two units change places between the runs. `label_swaps.py` finds each unit's
best match in the other run in each 6 h of the recording, for units with 1,000
spikes or more there (`results/label_swaps_48h2.csv`). Agreement is the share of the
two units' spikes, taken together, that have a spike of the other within 5 samples.
`main`'s units 16 and 2014 match the run's 16 and 2013 up to hour 24, with
agreements of 0.58 to 0.82, and the run's 2013 and 16 from hour 36, with 0.42 to
0.62. From hour 24 to 36 no match of the four is over 0.43. By the last window the
templates have changed places too (`results/label_swaps_48h2_templates.csv`):
`main`'s 16 has a cosine of 0.98 to the run's 2013 and 0.84 to its 16. In each run
the two units' templates come to a cosine of 0.88 of each other between windows 36
and 41 and move apart after it, and each moves by small steps, with a cosine of
0.998 or more from window to window, so the templates do not say in which run a unit
left its cell. Conjecture: the two units are two cells, and at least one of the runs
hands them over to each other. The low agreement from hour 24 on would also fit two
units that each hold spikes of both. No other unit of TT4 to TT12 changes its match,
counting matches with an agreement of 0.3 or more, on TTM-003-48H-2, nor does any
between `main` and `noisescale_slow12h` on TTM-003-48H.

With the slow floor made from one sort, then, a real carry of TTM-003-48H-2 stays
within the limits set for its replay, and its counts change in the same direction in
each state as on TTM-003-48H: fewer in NREM and REM, more in spontaneous wake and in
the deprivation. None of these comparisons says how many of the added spikes are the
units', or how many of those it leaves out were. The defaults are unchanged.

## Files

- `run.sh`: the commands as run.
- `pick_pieces.py`: the pieces.
- `surrogate_fits.py`: fits and admissions on the pieces and their surrogates, with
  `--check`, and with `--times` every accepted fit's frame.
- `piece_agreement.py`: the native pieces' fits at `main`'s floor beside `main`'s.
- `summarize.py`, `effective_bar.py`: the tables above.
- `cross_tetrode.py`: cross-tetrode correlograms and binned r of two runs' spikes
  by state.
- `wake_coincidence.py`: the same r for the wake pieces' fits and for the runs'
  spikes in those pieces.
- `foreign_fits.py`: fits of the pieces with templates from other tetrodes added to
  each tetrode's units.
- `foreign_summary.py`: their rates by piece and kind, the snr of the donors' new
  fits and of the units' and the donors' added fits, and the donors' new fits by
  cosine.
- `sleepless_span.py`: the slow level with the sleep of part of a recording left out.
- `label_swaps.py`: units of two runs whose best match changes along the recording.
- `results/`: the outputs of these scripts and of `../periodic-signals`'s
  `compare_cleaned.py` and `replicate_summary.py`. The frames of the wake pieces'
  fits (162 MB) and of the fits with templates from other tetrodes (558 MB) are not
  kept in the repository; `run.sh` writes them again.
