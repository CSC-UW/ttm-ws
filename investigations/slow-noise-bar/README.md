---
title: A slow noise level for the carry's snr floor
updated: 2026-12-21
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
`results/effective_bar_48h.csv`). Median effective floor on the native pieces:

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
false.

So in a real carry the factor moves the share of crossings with a sorted spike the
same way as the replay, as far or further in each state, and the two rate ratios
above further toward the crossings'. On TT4 to TT12 it leaves more of each run's
unit spikes outside the other's units than two sorts of one binary do (8.1 and 10.4
% against 7.3 and 6.8 %), most on TT9 and in the two re-seed units above, while
fewer units keep under 0.8 (three and five against six and four). In the deprivation
it adds 44 % to TT4 to TT12's unit spikes, and their correlation across tetrodes
does not say whether they are the units' spikes. The defaults are unchanged.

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
- `results/`: the outputs of these scripts and of `../periodic-signals`'s
  `compare_cleaned.py` and `replicate_summary.py`. The frames of the wake pieces'
  fits (162 MB) are not kept in the repository; `run.sh` writes them again.
