---
title: A slow noise level for the carry's snr floor
updated: 2026-12-18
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
binary, whitening, seed bank and the MountainSort5 sorts of `main`'s re-seeds
(step 6). Its sigma is multiplied by the factor table (`ttm-sort carry
--noise-scale`, ttm-ws 1b1f482). The table is rand-rem-ws's
`results/scale_table_TTM-003-48H.csv`, copied into the run as `noise_scale.csv`.
All other parameters, the pulse table and the bad periods are `main`'s. It started
on 2026-12-18 at 22:25 CST. Its results are not part of this note as of 2026-12-18,
so the second question is open.

## Files

- `run.sh`: the commands as run.
- `pick_pieces.py`: the pieces.
- `surrogate_fits.py`: fits and admissions on the pieces and their surrogates, with
  `--check`.
- `piece_agreement.py`: the native pieces' fits at `main`'s floor beside `main`'s.
- `summarize.py`, `effective_bar.py`: the tables above.
- `results/`: their outputs.
