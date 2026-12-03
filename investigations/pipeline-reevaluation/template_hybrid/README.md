---
title: The SD1 variants on the template hybrid
updated: 2026-12-02
---

# The SD1 variants on the template hybrid

The SD1 hybrid (`../hybrid/`) plants real spikes of donor units, so each
planted spike carries the donor's noise on top of SD1's, and the shape
floor rejects more of them than it would of native spikes of the same
size. The carry bake-off's hybrid (`investigations/carry-bakeoff/`,
"Ground truth") plants clean templates and so errs the other way. The
variants chosen on the SD1 hybrid were run on it unchanged and scored by
the SD1 hybrid's rule, to see which of the SD1 results hold on both.
Bulk files are under
`/Volumes/scratch/gfindlay/ttm_pipeline_reeval/template_hybrid/`, and the
admission replays under
`/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid/replay/tmpl_*`.

## The hybrid

21 units added to the first 12 windows (6 h) of TTM-003-48H on the aligned
reference (`make_hybrid.py` there has the full plan). Each is a seed-bank
template from another tetrode with its wires permuted, scaled to a trough
of 5 to 14 excised-MAD noise units on its destination tetrode. Two
("similar", GT12 on TT4 and GT17 on TT11) are mixed with a real unit of
their tetrode to cosine about 0.85, three fire in every laser pulse
(GT6, GT13, GT16), and two stop at window 6 (GT7, GT8). Spikes come in
bursts with tails at 0.85, 0.7 and 0.6 of full size, vary 7 % in size,
and are silent in and after pulses for the units not driven. Sizes
follow a course over the 6 h (constant, falling to 0.6, rising to 1.3, a
dip to 0.7, or a step to 0.75 at 2.5 h), and each wire's gain drifts by
up to 20 %.

## Code

- `runs.sh` runs the two seeds (MountainSort5 at 5.5 and at 4.5 on the
  hybrid's window 0) and the five carries below, with the SD1 runs'
  settings (`--no-pulse-relax`, 48H's pulse table and bad periods).
- `runs_seedfloor.sh` rebuilds the 4.5 seed's bank from the same sort with
  the seed bank's snr floor at 4.5 (production 5.0) and carries it. Its
  circus-omp carry was first refused for a floor that differed from the
  seed's and was run again with the floor set, as the script now has it.
  Bash re-read the script after that edit and started a second copy of
  the same carry, which resumed in the same directory from window 5 and
  logged the same counts as the first in every window. Every saved file
  of that run passes its CRC check, and scoring it twice gave the same
  `template_score.csv`.
- `score.py` scores one run by `../hybrid/score.py`'s rule and functions
  (the one-to-one match within 10 samples, the best unit b, found, false,
  split, merged and the reasons for misses), with the hybrid's own truth.
  Scored time is the hybrid less 0.1 s at each end, the planted unit's
  tetrode's bad periods, and every laser pulse from onset to 100 ms after
  offset. It also gives found for burst tails alone and found and false
  per window.
- `compare.py` puts runs side by side and writes `results.csv` and
  `results_windows.csv` (per planted unit and run, and per window).
- Floors are replayed on a finished run's fits with
  `../hybrid/readmit_floors.py` (templates stay the run's).
- `score_pulses.py` scores the laser pulses, which `score.py` leaves out
  (below), and `compare_pulses.py` puts runs' pulse scores side by side.
- `runs_burg.sh` carries the four runs with peel again with the noise fit
  signed off for a peel carry, and `runs_spread_yw.sh` runs a control for
  it (below).
- `runs_matcher.sh` carries `t45s45_cx`'s and `cx`'s banks with
  circus-omp's selection held to the amplitude bounds, the matcher floor
  raised, and units that accept almost nothing left out of the matching
  (below).
- `runs_rescore.sh` admits `t45s45_cx`'s and `t45s45_cxg`'s saved fits
  again with the scores taken on other residuals
  (`../rescore_admission.py`) and scores each (below).

## Runs

| Run | Seed | Matcher | Shape floor |
|---|---|---|---|
| `cx` (production) | MountainSort5 5.5 | circus-omp | 0.5 |
| `t45_cx` | MountainSort5 4.5 | circus-omp | 0.5 |
| `peel` | `cx`'s bank | peel-e8 | 0.5 |
| `peel_cos0` | `cx`'s bank | peel-e8 | none |
| `t45_peel_cos0` | `t45_cx`'s bank | peel-e8 | none |
| `t45s45_cx` | MountainSort5 4.5, seed floor 4.5 | circus-omp | 0.5 |
| `t45s45_peel_cos0` | `t45s45_cx`'s bank | peel-e8 | none |
| `peel_burg`, `peel_cos0_burg`, `t45_peel_cos0_burg`, `t45s45_peel_cos0_burg` | as without `_burg` | peelmatch 0.4.0, Burg's method on spread pieces | as without `_burg` |
| `t45s45_peel_cos0_ywspread` | `t45s45_cx`'s bank | peelmatch 0.4.0, default estimator on spread pieces | none |
| `t45s45_cxg`, `cxg` | `t45s45_cx`'s, `cx`'s bank | circus-omp, selection held to the bounds | 0.5 |
| `t45s45_cx_mf45`, `t45s45_cxg_mf45` | `t45s45_cx`'s bank | circus-omp, stock or held selection, matcher floor 4.5 | 0.5 |
| `t45s45_cx_ret`, `t45s45_cxg_ret` | `t45s45_cx`'s bank | as `t45s45_cx` and `t45s45_cxg`, with retirement | 0.5 |
| `rescored/t45s45_cx__*`, `rescored/t45s45_cxg__*` | as `t45s45_cx`, `t45s45_cxg` | their fits, admitted again on another residual | 0.5 |

`t45_peel_cos0` is the variant the SD1 hybrid favoured. The seed bank's
snr floor is production's 5.0 in all but the last two.

## Results

Found/false per planted unit (MAD is the trough in window 0):

| Unit | Tetrode | MAD | Kind | Course | cx | t45_cx | peel | peel_cos0 | t45_peel_cos0 |
|---|---|---|---|---|---|---|---|---|---|
| GT0 | TT1 | 5.0 | plain | down | 0.32/0.03 | 0.33/0.02 | 0.21/0.00 | 0.24/0.05 | 0.25/0.01 |
| GT1 | TT1 | 9.0 | plain | flat | 0.99/0.46 | 0.99/0.12 | 0.97/0.15 | 0.97/0.30 | 0.95/0.02 |
| GT2 | TT3 | 5.5 | plain | up | 1.00/0.00 | 1.00/0.00 | 1.00/0.00 | 1.00/0.00 | 1.00/0.00 |
| GT3 | TT3 | 12.0 | plain | dip | 0.99/0.00 | 0.99/0.00 | 0.99/0.00 | 0.99/0.00 | 0.99/0.00 |
| GT4 | TT9 | 5.0 | plain | flat | 0.97/0.29 | 0.74/0.33 | 0.94/0.09 | 0.96/0.16 | 0.83/0.15 |
| GT5 | TT9 | 7.0 | plain | step | 0.61/0.03 | 0.61/0.01 | 0.49/0.00 | 0.60/0.03 | 0.59/0.01 |
| GT6 | TT13 | 9.0 | driven | dip | 0.99/0.10 | 0.99/0.11 | 0.96/0.03 | 0.96/0.04 | 0.96/0.02 |
| GT7 | TT13 | 10.0 | leaves | flat | 1.00/0.06 | 1.00/0.07 | 1.00/0.01 | 1.00/0.01 | 1.00/0.00 |
| GT8 | TT14 | 5.0 | leaves | flat | 0.94/0.00 | 0.52/0.02 | 0.93/0.00 | 0.94/0.01 | 0.56/0.28 |
| GT9 | TT14 | 8.0 | plain | down | 1.00/0.00 | 1.00/0.00 | 0.99/0.00 | 0.99/0.00 | 0.99/0.00 |
| GT10 | TT16 | 5.5 | plain | flat | 0.97/0.00 | 0.97/0.00 | 0.95/0.00 | 0.96/0.00 | 0.96/0.01 |
| GT11 | TT16 | 14.0 | plain | up | 1.00/0.00 | 1.00/0.00 | 0.99/0.00 | 0.99/0.00 | 0.99/0.00 |
| GT12 | TT4 | 6.0 | similar | down | 0.73/0.39 | 0.75/0.27 | 0.68/0.11 | 0.68/0.26 | 0.72/0.09 |
| GT13 | TT6 | 10.0 | driven | flat | 0.98/0.02 | 0.99/0.02 | 0.96/0.00 | 0.98/0.01 | 0.98/0.02 |
| GT14 | TT6 | 9.0 | plain | step | 0.88/0.12 | 0.88/0.14 | 0.76/0.02 | 0.84/0.05 | 0.85/0.07 |
| GT15 | TT7 | 5.0 | plain | dip | 0.48/0.02 | 0.49/0.02 | 0.36/0.00 | 0.43/0.02 | 0.44/0.01 |
| GT16 | TT10 | 5.0 | driven | flat | 0.96/0.02 | 0.04/2.26 | 0.87/0.00 | 0.97/0.03 | 0.03/1.81 |
| GT17 | TT11 | 7.0 | similar | up | 0.96/0.86 | 0.96/0.81 | 0.94/0.35 | 0.95/0.53 | 0.95/0.51 |
| GT18 | TT12 | 5.5 | plain | down | 0.54/0.00 | 0.73/0.00 | 0.49/0.00 | 0.59/0.00 | 0.58/0.00 |
| GT19 | TT5 | 12.0 | plain | flat | 1.00/0.00 | 1.00/0.00 | 1.00/0.00 | 1.00/0.00 | 1.00/0.00 |
| GT20 | TT8 | 6.0 | plain | down | 0.16/0.68 | 0.26/0.34 | 0.09/1.21 | 0.11/1.64 | 0.20/0.54 |

Medians over the 19 units that are not "similar", and the number of the
21 with found at least 0.8 and false at most 0.1:

| Run | Found | False | Found >= 0.8, false <= 0.1 |
|---|---|---|---|
| cx | 0.971 | 0.018 | 10 |
| t45_cx | 0.968 | 0.020 | 8 |
| peel | 0.953 | 0.002 | 12 |
| peel_cos0 | 0.963 | 0.011 | 12 |
| t45_peel_cos0 | 0.954 | 0.014 | 11 |

- Production's seed bank has a template within shift-cosine 0.98 of 20
  of the 21 planted units, and 0.91 of GT20's (unit 31, which also holds
  a real unit of TT8: 81 % of its accepted spikes match no planted
  spike). Both
  "similar" units have their own templates; the SD1 hybrid's look-alike
  pairs, at cosine 0.95, never did.
- What production misses is mostly fits under the snr floor (4.5): 0.50
  of GT0's planted spikes, 0.44 of GT15's, 0.56 of GT20's and 0.23 of
  GT12's. The shape floor rejects 0.23 of GT5's and 0.10 of GT0's, and at
  most 0.04 of any other unit's. Another unit of TT12 takes 0.33 of GT18's
  spikes.
- Of the seven units where production's false is over 0.1, peel has less
  on six (GT1 0.46 to 0.15, GT4 0.29 to 0.09, GT12 0.39 to 0.11, GT17 0.86
  to 0.35, GT14 0.12 to 0.02, GT6 0.10 to 0.03) and more on GT20 (0.68 to
  1.21). It finds less of the small units (GT0 0.32 to 0.21, GT5 0.61 to
  0.49, GT14 0.88 to 0.76, GT15 0.48 to 0.36, GT16 0.96 to 0.87) and of
  the burst tails (0.05 to 0.19 less on 15 of the 21 units). Without the shape floor peel regains most of that
  found (GT5 0.60, GT14 0.84, GT16 0.97) and keeps most of its lower false
  (GT1 0.30, GT4 0.16, GT12 0.26, GT17 0.53).
- All of `t45_cx`'s losses (GT4, GT8, GT16) come from the seed bank's snr
  floor, not from the clustering. MountainSort5 at 4.5 put 68 % of GT16's
  window-0 spikes into one cluster of purity 0.99 (45 % at 5.5), 51 % of
  GT4's into one of purity 0.91 (11 %) and 84 % of GT8's into one of
  purity 1.00 (55 %). None of the three is in the seed bank. Recomputed
  from 500 spikes each, their snr is 4.90, 4.98 and 4.91, under the seed
  floor of 5.0. At 5.5, which detects fewer of each unit's spikes and so
  the larger ones, the same units' clusters have snr 5.26, 5.56 and 5.43
  and were kept.
- Two of the three dropped units then took over a neighbouring template.
  GT4's and GT8's spikes were fitted by a template of TT9 and one of TT14
  (shift-cosine 0.74 and 0.79 to them), which moved toward them through
  the 0.2 blend. Their found rose from 0.05 and 0.06 in window 0 to 0.90
  and 0.88 by window 4 or 5. TT14's template (unit 58) had 447 accepted
  spikes in window 0, 64 % of them GT8's, and 4,136 in window 4, nearly
  all GT8's. After GT8 stopped it had about 10 per window, so whatever it
  was seeded from was no longer tracked. Whether that seed cluster was a
  real unit cannot be told on this hybrid. GT16's nearest template had
  shift-cosine 0.53, fits under the snr floor took 0.59 of its planted
  spikes, and it was never found (0.04). The next section rebuilds the
  bank with the floor at 4.5.

### The 4.5 seed with a seed floor of 4.5 (`runs_seedfloor.sh`)

`t45_cx`'s MountainSort5 sort, with the seed bank's snr floor at 4.5: 93
clusters, 87 with snr at least 4.5 and 100 spikes, 78 after merging at
cosine 0.95 (production's bank has 65 templates, `t45_cx`'s 68). Every
planted unit has a template within shift-cosine 0.96 of it.

Units whose found or false moves by 0.03 or more from the run with
production's bank and the same matcher:

| Unit | cx | t45s45_cx | peel_cos0 | t45s45_peel_cos0 |
|---|---|---|---|---|
| GT0 | 0.32/0.03 | 0.35/0.03 | 0.24/0.05 | 0.25/0.01 |
| GT1 | 0.99/0.46 | 0.99/0.13 | 0.97/0.30 | 0.95/0.02 |
| GT12 | 0.73/0.39 | 0.75/0.27 | 0.68/0.26 | 0.72/0.10 |
| GT18 | 0.54/0.00 | 0.71/0.00 | 0.59/0.00 | 0.58/0.00 |
| GT20 | 0.16/0.68 | 0.27/0.35 | 0.11/1.64 | 0.20/0.52 |
| median, not similar | 0.971/0.018 | 0.972/0.012 | 0.963/0.011 | 0.958/0.009 |
| found >= 0.8, false <= 0.1 | 10 | 10 | 12 | 13 |

- GT4, GT8 and GT16, which the 4.5 seed lost with the floor at 5.0, are
  found as in production: 0.97/0.29, 0.95/0.00 and 0.96/0.01 with
  circus-omp, 0.96/0.14, 0.95/0.01 and 0.97/0.01 with peel.
- Every unit not in the table moves by less than 0.03 in found and in
  false; with circus-omp none loses more than 0.002 of found or gains
  more than 0.011 of false. The changes are on tetrodes where the bank
  differs. TT1 has four
  templates against production's two, and the share of GT1's matched
  unit's spikes that match no planted spike falls from 0.32 to 0.11 with
  circus-omp (0.24 to 0.02 with peel). TT8 has four against two, and
  GT20's share falls from 0.81 to 0.57 (0.94 to 0.72). TT12 has six
  against seven, and another unit takes 0.09 of GT18's spikes against
  0.28 with circus-omp, but 0.26 against 0.27 with peel.
- Against production, `t45s45_peel_cos0` reaches found 0.8 with false 0.1
  on GT1, GT6 and GT14 as well, through lower false, and loses no unit
  from that count. It finds 0.03 to 0.07 less of GT0, GT1, GT5, GT14 and
  GT15, and 0.05 to 0.13 less of the burst tails on six units.
- Whether the extra templates of a 4.5 floor would be units or noise on
  real tetrodes is not tested here. On SD1, MountainSort5 at 4.5 with the
  floor at 5.0 already added near-noise units on TT2, TT14 and TT15. On
  SD1 the floor at 4.5 adds eight units, three of them `main`'s units
  that the floor of 5.0 lost and three with under 400 spikes on TT3
  (`../hybrid/README.md`, "The seed floor at 4.5").

### Peel's noise fit as signed off (`runs_burg.sh`)

The four carries with peel above fitted each tetrode's noise on the first
60 s of each window with peel's default estimator. On this hybrid that
fit is badly off on TT8's wire 1 in windows 2 and 4 without failing
(`../README.md`). `runs_burg.sh` carries the four again with the fit
signed off for a peel carry on 2026-12-01: Burg's method on 60 pieces of
1 s spread over each window (peelmatch 0.4.0, `peelpkg-burg` in
`../peel_matcher.py`). Banks and other settings are the earlier runs',
peelmatch's kernel is a byte copy of the one they used, and its matcher
differs from theirs only in the noise fit. The three seeds' whitening
files are the same (the whitening depends on the binary, not the seed),
so all these runs share each window's noise fit and differ in their
banks. `runs_spread_yw.sh` keeps the default estimator on the spread
pieces (`t45s45_peel_cos0_ywspread`), to tell the pieces' part from the
estimator's. Per unit and window in `results_burg.csv` and
`results_burg_windows.csv`, pulses in `results_burg_pulses.csv`.

Units whose found or false moves by 0.02 or more in any pair (`_b` is the
run with Burg on spread pieces, `_yw` the control):

| Unit | Tetrode | peel | peel_b | peel_cos0 | peel_cos0_b | t45_peel_cos0 | t45_peel_cos0_b | t45s45_peel_cos0 | t45s45_peel_cos0_yw | t45s45_peel_cos0_b |
|---|---|---|---|---|---|---|---|---|---|---|
| GT4 | TT9 | 0.94/0.09 | 0.94/0.04 | 0.96/0.16 | 0.96/0.08 | 0.83/0.15 | 0.82/0.13 | 0.96/0.14 | 0.96/0.07 | 0.96/0.08 |
| GT8 | TT14 | 0.93/0.00 | 0.93/0.00 | 0.94/0.01 | 0.94/0.01 | 0.56/0.28 | 0.57/0.26 | 0.95/0.01 | 0.94/0.01 | 0.94/0.01 |
| GT12 | TT4 | 0.68/0.11 | 0.68/0.13 | 0.68/0.26 | 0.68/0.29 | 0.72/0.09 | 0.72/0.10 | 0.72/0.10 | 0.72/0.10 | 0.72/0.11 |
| GT16 | TT10 | 0.87/0.00 | 0.87/0.00 | 0.97/0.03 | 0.97/0.03 | 0.03/1.81 | 0.04/1.90 | 0.97/0.01 | 0.97/0.01 | 0.97/0.01 |
| GT17 | TT11 | 0.94/0.35 | 0.94/0.37 | 0.95/0.53 | 0.95/0.56 | 0.95/0.51 | 0.95/0.56 | 0.95/0.56 | 0.95/0.53 | 0.95/0.58 |
| GT18 | TT12 | 0.49/0.00 | 0.54/0.00 | 0.59/0.00 | 0.65/0.00 | 0.58/0.00 | 0.64/0.00 | 0.58/0.00 | 0.58/0.00 | 0.65/0.00 |
| GT20 | TT8 | 0.09/1.21 | 0.09/0.99 | 0.11/1.64 | 0.11/1.20 | 0.20/0.54 | 0.20/0.27 | 0.20/0.52 | 0.20/0.23 | 0.20/0.27 |
| median, not similar | | 0.953/0.002 | 0.953/0.002 | 0.963/0.011 | 0.961/0.016 | 0.954/0.014 | 0.954/0.014 | 0.958/0.009 | 0.958/0.009 | 0.958/0.009 |
| found >= 0.8, false <= 0.1 | | 12 | 12 | 12 | 13 | 11 | 11 | 13 | 14 | 14 |

- With the default estimator, moving the fit from the first minute to
  the spread pieces (`t45s45_peel_cos0` against `_yw`) lowers false on
  three units, GT20 from 0.52 to 0.23, GT4 from 0.14 to 0.07 and GT17
  from 0.56 to 0.53, and moves found by -0.004 to +0.008. GT20's false
  falls most in windows 2 and 4 (0.49 to 0.17, 0.86 to 0.20), where the
  first-minute fit put TT8's wire 1 at 0.56 and 0.58 of Burg's level,
  and GT4's nearly all in window 1 (0.69 to 0.10), where it put TT9's
  wire 1 at 0.66. Over the 12 windows the rank correlation between that
  ratio, the smallest over a tetrode's wires, and the fall in false with
  Burg is -0.64 to -0.73 for GT20 and -0.71 to -0.76 for GT4 in the four
  pairs. GT20's false also falls in windows whose ratio is like the
  others', which fits false fits in the bad windows having moved its
  template (conjecture).
- Burg's method on the same pieces (`_yw` against `_b`) then adds 0.076
  of found to GT18 on TT12, in every window, with no false, and 0.06,
  0.04 and 0.02 of false to GT17, GT20 and GT12; no other unit moves by
  0.005 in found or 0.01 in false. On spread pieces Burg's spectrum is
  still 2 to 9 % below the default's between 5 and 7 kHz on TT4 and TT12,
  inside the filter's roll-off, and GT18's template has 1.07 to 1.12
  times its energy under Burg in the four windows with pulses. On quiet
  windows held out from the fit, Burg's filter leaves 1 to 15 % less
  power than the default's on those two tetrodes, and its squared level
  matches what it leaves (`../README.md`). The estimator, not the pieces,
  gives GT18's gain.
- Over the four pairs (each earlier run against its `_b`), GT20 loses
  0.21 to 0.44 of false and GT4 0.02 to 0.08, GT18 gains 0.05 to 0.07 of
  found, GT12 and GT17 gain 0.01 to 0.05 of false, and GT16, which
  `t45_peel_cos0`'s bank never found, 0.09. No unit loses more than
  0.008 of found, and burst tails move by -0.012 to +0.033. GT4 reaching
  false 0.1 is the only change to the count, and `t45s45_peel_cos0` keeps
  the most units at found 0.8 and false 0.1 (14, production 10).
- In the pulses, found for the half-size spikes of GT6, GT13 and GT16
  rises by 0.01 to 0.035 with Burg (GT16 in `t45_peel_cos0`, never
  found, aside; in `t45s45_peel_cos0`, from
  0.22/0.32/0.18 to 0.23/0.35/0.20), most of it from the pieces
  (0.23/0.34/0.20 in `_yw`). The silent units' best units take more
  spikes in pulses (mean 0.43 to 0.55, 0.63 to 0.83, 0.47 to 0.59 and
  0.48 to 0.61 Hz; 0.55 in `_yw`), nearly all of it in the best units of
  GT12 and GT17 (1.2 to 2.6 Hz and 0.5 to 0.9 Hz more), whose templates
  are mixed with real units of TT4 and TT11; GT4's falls by 0.10 to 0.12
  Hz. The real units' median in-pulse over outside rate rises from 0.05,
  0.09, 0.12 and 0.12 to 0.09, 0.15, 0.15 and 0.17 (0.13 in `_yw`;
  production 0.25). Which of the added in-pulse spikes are true cannot
  be told here. On the pulse hybrid at the same theta, Burg found up to
  0.04 more of the planted in-pulse spikes with up to 1.21 times the
  false fits (`../README.md`).

### circus-omp's selection, its floor and retirement (`runs_matcher.sh`)

The pinned circus-omp selects a template at each step when its
amplitude estimate is over 0.25, whatever the amplitude bounds. The
carry's matcher floor (`match_snr_floor` 2.5, a lower bound of
max(0.2, 2.5 sigma over the template's norm)) only sets when it stops
(5 rounds without a fit inside the bounds) and which fits it returns
(`../README.md`). `runs_matcher.sh` carries `t45s45_cx`'s bank with the
selection held to the bounds (`../omp_gated.py`, "gated": a template is
selected only when its estimate is over max(0.25, its lower bound)),
with the floor at 4.5, with both, and with retirement
(`../retire_units.py`: a unit with under 100 accepted spikes in each of
the last 2 windows it was matched in is not matched until window 6 or
12, where all units are), and `cx`'s bank with gated selection.
Everything else is `runs.sh`'s, so the pulse rule is off. Per unit and
window in `results_matcher.csv` and `results_matcher_windows.csv`,
pulses in `results_matcher_pulses.csv`, and per run and window the
carry's accepted spikes, fits and matching time in
`results_matcher_timing.csv`.

The six carries ran at the same time, beside the 48H trial, so their
matching times compare with each other and not with `t45s45_cx` and
`cx`, which ran in earlier batches. `t45s45_cx_ret` and
`t45s45_cx_mf45` are stock selection in the same batch. Window 1 is
apart because it has 10.7 to 26.3 million fits; in `t45s45_cx`, 46 % of
them are on TT1, TT3, TT4, TT14, TT15 and TT16 between 600 and 870 s
into it.

| Run | Fits, millions | Accepted, millions | Matching, min (windows but 1) | Matching, min (window 1) |
|---|---|---|---|---|
| `t45s45_cx` (earlier batch) | 139.2 | 19.38 | 97.3 | 33.1 |
| `t45s45_cx_ret` | 136.6 | 19.37 | 93.6 | 41.1 |
| `t45s45_cx_mf45` | 39.2 | 15.06 | 73.5 | 38.0 |
| `t45s45_cxg` | 99.3 | 18.42 | 41.3 | 21.9 |
| `t45s45_cxg_ret` | 96.6 | 18.42 | 37.6 | 21.5 |
| `t45s45_cxg_mf45` | 28.6 | 15.17 | 20.2 | 11.2 |
| `cx` (earlier batch) | 119.0 | 18.31 | 63.7 | 34.5 |
| `cxg` | 89.2 | 17.45 | 33.4 | 17.4 |

Units whose found or false moves by 0.02 or more between any two of
these runs (the runs with retirement are left out, below):

| Unit | Tetrode | t45s45_cx | t45s45_cxg | t45s45_cx_mf45 | t45s45_cxg_mf45 | cx | cxg |
|---|---|---|---|---|---|---|---|
| GT0 | TT1 | 0.35/0.03 | 0.34/0.01 | 0.29/0.00 | 0.29/0.00 | 0.32/0.03 | 0.31/0.02 |
| GT1 | TT1 | 0.99/0.13 | 0.99/0.11 | 0.98/0.04 | 0.98/0.03 | 0.99/0.46 | 0.99/0.41 |
| GT4 | TT9 | 0.97/0.29 | 0.96/0.17 | 0.96/0.08 | 0.96/0.07 | 0.97/0.29 | 0.96/0.18 |
| GT5 | TT9 | 0.62/0.00 | 0.60/0.00 | 0.56/0.00 | 0.56/0.00 | 0.61/0.03 | 0.60/0.02 |
| GT6 | TT13 | 0.99/0.11 | 0.99/0.09 | 0.98/0.05 | 0.98/0.04 | 0.99/0.10 | 0.99/0.09 |
| GT7 | TT13 | 1.00/0.05 | 1.00/0.04 | 1.00/0.03 | 1.00/0.02 | 1.00/0.06 | 1.00/0.06 |
| GT12 | TT4 | 0.75/0.27 | 0.73/0.29 | 0.70/0.13 | 0.69/0.17 | 0.73/0.39 | 0.71/0.41 |
| GT14 | TT6 | 0.88/0.13 | 0.87/0.11 | 0.81/0.06 | 0.79/0.06 | 0.88/0.12 | 0.86/0.10 |
| GT15 | TT7 | 0.49/0.02 | 0.46/0.01 | 0.38/0.00 | 0.39/0.01 | 0.48/0.02 | 0.46/0.01 |
| GT16 | TT10 | 0.96/0.01 | 0.95/0.00 | 0.90/0.00 | 0.89/0.00 | 0.96/0.02 | 0.94/0.01 |
| GT17 | TT11 | 0.96/0.85 | 0.96/0.76 | 0.95/0.42 | 0.94/0.43 | 0.96/0.86 | 0.96/0.77 |
| GT18 | TT12 | 0.71/0.00 | 0.70/0.00 | 0.59/0.00 | 0.63/0.00 | 0.54/0.00 | 0.52/0.00 |
| GT20 | TT8 | 0.27/0.35 | 0.25/0.31 | 0.19/0.23 | 0.19/0.18 | 0.16/0.68 | 0.15/0.67 |
| median, not similar | | 0.972/0.012 | 0.971/0.004 | 0.967/0.003 | 0.966/0.002 | 0.971/0.018 | 0.971/0.011 |
| found >= 0.8, false <= 0.1 | | 10 | 11 | 14 | 13 | 10 | 11 |

- Gated selection returns 29 % fewer fits on `t45s45_cx`'s bank (25 %
  on `cx`'s) and takes 0.44 of the matching time of stock selection in
  the same batch outside window 1 (41.3 against 93.6 min), 0.53 in
  window 1. It accepts 4.9 % fewer spikes (4.7 % on `cx`'s bank). Found
  falls by 0.013 to 0.025 on eight units, most on GT15 (0.025) and GT5
  (0.018), and false falls by 0.01 or more on eight, most on GT4 (0.29
  to 0.17) and GT17 (0.85 to 0.76); GT12's rises by 0.018. Burst tails
  lose up to 0.04 (GT16). Both banks move alike.
- Of stock selection's accepted spikes in windows 2 and 7, 2.6 to 3.0 %
  have an snr under the admission floor of 4.5 by the matcher's own
  amplitude, though their snr on the peeled snippet is over it; with
  gated selection none do. Stock selection's fits under the bounds are
  left out of what it returns and so of the residual the scores are
  taken on.
- The floor at 4.5 with stock selection returns 72 % fewer fits but
  saves only 21 % of the matching time, since selection is unchanged.
  It accepts 22 % fewer spikes. Found falls by 0.049 to 0.124 on eight
  units (GT18 0.71 to 0.59, GT15 0.49 to 0.38) and false by 0.01 or
  more on twelve, most on GT17 (0.85 to 0.42), GT4 (0.29 to 0.08) and
  GT12 (0.27 to 0.13). Few of the lost spikes are under the floor by
  the matcher's amplitude: 0.6 % of the accepted spikes of GT18's best
  unit in `t45s45_cx` are, and that unit accepts 18 % fewer with the
  floor. GT16's lost found goes nearly all to the shape floor (0.02 to
  0.08 of its planted spikes rejected for shape), and GT18's to the
  shape floor (0.06 to 0.10), to another unit (0.09 to 0.14) and to no
  fit. Burst tails lose up to 0.14 (GT16).
- Gated selection with the floor at 4.5 takes 0.22 of stock's matching
  time outside window 1 (20.2 against 93.6 min) and scores like the
  floor at 4.5 alone, found within 0.035 and false within 0.05 unit by
  unit.
- Retirement left out two of TT13's native units from window 2 and one
  of TT14's from window 8, and with gated selection also TT2's unit 5,
  matching them again in window 6. It saves 2 to 3 % of the fits, found
  moves by 0.0005 or less and false by 0.009 or less, and in pulses
  GT6's half-size found (TT13) falls from 0.46 to 0.44 with stock
  selection and 0.45 to 0.44 with gated. TT13 and TT14 carry
  planted units here, so the hybrid has no tetrode as dead as TT3,
  TT13 and TT14 are on 48H, where most of the time goes
  (`../README.md`).
- In the pulses, without the pulse rule, gated selection lowers found
  for GT16's first three spikes from 0.86 to 0.81 and for its half-size
  spikes from 0.276 to 0.255, and the share of those with no fit rises
  from 0.07 to 0.11; GT6 and GT13 move by 0.01 or less. With the floor
  at 4.5, GT16's first three fall to 0.64 and its half-size spikes to
  0.17, and 0.57 of the half-size spikes have no fit (GT6 0.38, GT13
  0.26). The pulse rule admits a sustained responder's fits down to snr
  2.5 in pulses, so a floor of 4.5 leaves it nothing to admit between
  2.5 and 4.5; these runs, without the rule, understate that loss. The
  silent units' best units take 0.86 Hz in pulses with gated selection
  (0.88 stock) and 0.53 with the floor at 4.5.

### Admission on other residuals (`runs_rescore.sh`)

The carry scores a fit's snr and cos_pl on the residual left by every fit
circus-omp returned, admitted or not. On 48H most of the fits that fail
admission are noise, and with that residual the carry accepts spikes on
a phase surrogate of the traces at 12 % (stock selection) and 6 %
(gated) of the native rate (`../README.md`, `negated_fits.py`).
`runs_rescore.sh` replays `t45s45_cx`'s and `t45s45_cxg`'s admission
from their saved fits and banks, without matching again, on the carry's
residual (recomputed: its reasons equal the saved ones on every fit), on
the residual left by the admitted fits only, and on the residual left by
the admitted fits and the fits at or over the snr floor by their own
size (`mf45`) or by their carry snr (`snr45`), each rescored once. The
templates are the carries' own, so this is a replay; a carry with
another residual would rebuild its templates from other spikes. Per unit
and window in `results_rescore.csv` and `results_rescore_windows.csv`,
pulses in `results_rescore_pulses.csv`.

| Run | Accepted, millions | Mean found | Mean false | Median found/false, not similar | found >= 0.8, false <= 0.1 |
|---|---|---|---|---|---|
| `t45s45_cx`, carry's residual | 19.38 | 0.848 | 0.107 | 0.972/0.012 | 10 |
| `t45s45_cx`, admitted only | 15.63 | 0.820 | 0.056 | 0.966/0.002 | 14 |
| `t45s45_cx`, `mf45` | 16.11 | 0.823 | 0.061 | 0.967/0.003 | 14 |
| `t45s45_cxg`, carry's residual | 18.42 | 0.842 | 0.092 | 0.971/0.004 | 11 |
| `t45s45_cxg`, admitted only | 15.52 | 0.819 | 0.054 | 0.966/0.002 | 14 |
| `t45s45_cxg`, `mf45` | 15.97 | 0.822 | 0.059 | 0.967/0.003 | 14 |

`snr45` scores within 0.001 of `mf45` on every summary.

- On `mf45` the two selections score alike: found within 0.008 and false
  within 0.01 unit by unit, but GT20 (0.267 stock, 0.222 gated).
- Against the carry's residual, with stock selection, `mf45` loses 0.05
  to 0.074 of found on seven units (GT15 0.487 to 0.413, GT18 0.714 to
  0.643, GT14 0.879 to 0.810, GT20, GT16 0.961 to 0.903, GT0, GT5) and
  lowers false by 0.01 or more on eleven (GT17 0.848 to 0.505, GT4 0.294
  to 0.090, GT1 0.125 to 0.043, GT20 0.347 to 0.267, GT12 0.268 to
  0.202, GT6 0.108 to 0.046). That is close to what the matcher floor at
  4.5 does (above), with less found lost on GT15 and GT18 and more false
  left on GT17.
- In the pulses, without the pulse rule, `mf45` lowers GT16's found for
  its first three spikes from 0.863 to 0.645 and for its half-size spikes
  from 0.276 to 0.171 (stock selection), as the matcher floor at 4.5 did
  (0.64 and 0.17), though no fit is removed. GT6 and GT13 lose 0.01 to
  0.05. The silent units' best units take 0.64 Hz in the pulses against
  0.88.
- Whether the found lost here is the price of the false removed, or a
  worse trade, these scores at one set of floors cannot say; on the
  real-spike hybrid, with the floors swept, the two residuals lie on
  nearly one curve of found against false (`../README.md`,
  `admit_hybrid_gated.py`).

### Floors replayed on `cx`

Templates stay `cx`'s, so the floors' effect on the template updates is
not included; with `cx`'s own floors the replay gives back every saved
reason.

| Unit | cx | shape 0.4 | shape none | snr 4.0 | snr 3.5 | snr 3.5, shape none |
|---|---|---|---|---|---|---|
| GT0 | 0.32/0.03 | 0.42/0.11 | 0.43/0.12 | 0.35/0.03 | 0.36/0.03 | 0.72/1.02 |
| GT1 | 0.99/0.46 | 0.99/0.99 | 0.99/1.02 | 0.99/0.47 | 0.99/0.48 | 1.00/4.36 |
| GT4 | 0.97/0.29 | 0.97/0.47 | 0.97/0.47 | 0.97/0.33 | 0.97/0.33 | 0.99/1.70 |
| GT5 | 0.61/0.03 | 0.84/0.29 | 0.84/0.35 | 0.61/0.03 | 0.61/0.03 | 0.95/2.60 |
| GT8 | 0.94/0.00 | 0.99/0.07 | 0.99/0.13 | 0.94/0.00 | 0.94/0.00 | 1.00/3.34 |
| GT12 | 0.73/0.39 | 0.73/0.47 | 0.73/0.47 | 0.81/0.57 | 0.85/0.68 | 0.90/1.74 |
| GT14 | 0.88/0.12 | 0.92/0.31 | 0.92/0.32 | 0.88/0.13 | 0.88/0.13 | 0.97/1.30 |
| GT15 | 0.48/0.02 | 0.51/0.03 | 0.51/0.03 | 0.54/0.03 | 0.55/0.03 | 0.80/0.38 |
| GT16 | 0.96/0.02 | 0.98/0.21 | 0.99/0.32 | 0.96/0.02 | 0.96/0.02 | 1.00/2.26 |
| GT17 | 0.96/0.86 | 0.96/0.97 | 0.96/0.97 | 0.97/1.10 | 0.97/1.22 | 0.98/2.47 |
| GT18 | 0.54/0.00 | 0.58/0.01 | 0.58/0.01 | 0.54/0.00 | 0.54/0.00 | 0.63/0.16 |
| GT20 | 0.16/0.68 | 0.18/0.89 | 0.18/0.90 | 0.21/0.84 | 0.23/0.90 | 0.43/2.44 |
| median, not similar | 0.971/0.018 | 0.989/0.066 | 0.990/0.104 | 0.972/0.018 | 0.972/0.018 | 0.997/0.997 |
| found >= 0.8, false <= 0.1 | 10 | 8 | 7 | 10 | 10 | 4 |

The units not shown change by 0.02 or less in found and false between
`cx` and no shape floor, except the false of GT6, GT7 and GT13, which
rises by 0.08, 0.04 and 0.03.

- With circus-omp, removing the shape floor raises found by 0.03 or more
  on six units, most on GT5 (0.23) and GT0 (0.10), and false by 0.05 or
  more on eleven (by 0.08 to 0.56). A floor of 0.4 does about what no
  floor does.
- Lowering the snr floor alone finds little more, because the fits it
  frees then fail the shape floor (GT0's shape rejections go from 0.10 to
  0.37 of its planted spikes at 3.5). With both floors down, found nears
  1 and false is about 1 for the median unit: what the two floors reject
  together is mostly not the planted units' spikes.

### Over the 6 h

- For the eight units of constant size, found moves by a median of 0.013
  over the 12 windows (largest minus smallest window) in production,
  0.019 to 0.030 in the others, and the mean change from one window to
  the next is 0.004 to 0.006.
- Found follows the planted size where it changes, alike in every
  variant. In production GT0 (falling to 0.6 of 5 MAD) goes from 0.72 in
  window 0 to 0.08 in window 11, GT18 from 0.73 to 0.32, GT20 from 0.30
  to 0.04 and GT12 from 0.89 to 0.48. GT15 (the dip to 0.7) goes 0.70,
  0.26 at the bottom, 0.80. After the step to 0.75 at 2.5 h, GT5 goes
  from 0.87 in window 4 to 0.40 to 0.49 in windows 5 to 11 and GT14 from
  0.97 to 0.78 to 0.84, with no trend back up.

## Laser pulses (`score_pulses.py`, `results_pulses.csv`)

GT6, GT13 and GT16 fire in most of the 232 delivered pulses of the 6 h:
from 3.5 to 8 ms after onset, a spike every 7 ms (at least 4 ms) until
offset, the first three at 1.0, 0.85 and 0.7 of full size and the rest
at 0.5, all copies of the unit's template. The runs above were made
without the pulse rule (`--no-pulse-relax`), as the SD1 runs were; the
pulse rule is replayed on their fits with `readmit_floors.py
pulse_relax=1` (`replay/tmpl_*_pulse`), which is exact because the
template updates leave out the pulses and 100 ms after them. In each
pulse, onset to offset plus 5 ms, GT6/GT13/GT16 (9, 10 and 5 MAD): found
for the first three spikes and for the half-size spikes, the share of
half-size spikes with no fit of the unit within 10 samples, the mean
rate of accepted spikes of the 18 silent planted units' best units from
5 ms after onset to 60 ms after offset (all false), and the median over
real units of their in-pulse over outside rate:

| Run | First three | Half size | Half size, no fit | Silent units, Hz | Real units, in/out |
|---|---|---|---|---|---|
| production as run (no pulse rule) | 0.97/0.99/0.84 | 0.44/0.52/0.27 | 0.04/0.02/0.06 | 1.04 | 0.25 |
| production with the pulse rule | 0.98/0.99/0.84 | 0.54/0.69/0.28 | 0.04/0.02/0.06 | 1.04 | 0.25 |
| peel, shape floor 0.5 | 0.91/0.95/0.53 | 0.22/0.29/0.10 | 0.78/0.69/0.83 | 0.43 | 0.05 |
| peel, no shape floor | 0.91/0.98/0.89 | 0.22/0.31/0.17 | 0.78/0.69/0.83 | 0.63 | 0.09 |
| 4.5 seed, floor 4.5, circus-omp, pulse rule | 0.98/1.00/0.86 | 0.57/0.70/0.29 | 0.05/0.02/0.07 | 0.88 | 0.28 |
| 4.5 seed, floor 4.5, peel, no shape floor | 0.90/0.98/0.90 | 0.21/0.32/0.18 | 0.79/0.68/0.82 | 0.48 | 0.12 |

- Peel has no fit near 68 to 83 % of the half-size spikes, against 2 to
  7 % for circus-omp. Peel takes no spike under 0.6 of its template
  (`amp_floor_z` 4 times `amp_sd` 0.10 under 1), so the pulse rule,
  which admits fits down to 0.3 of the unit's median, changes 1 to 27 of
  peel's fits and none of these numbers.
- With circus-omp, the pulse rule raises found for the half-size spikes
  of the two large units (0.44 to 0.54, 0.52 to 0.69) and leaves the
  5 MAD unit at 0.28; most of what it still misses there fails the snr
  or relative floor.
- The silent units' best units take fewer spikes in pulses with peel
  (0.43 to 0.63 Hz against 1.04).
- The real unit with the largest in/out rate, on TT4 (18.9 in
  production), has 14.5 with peel and 20.4 with the pulse rule.

## Against the SD1 hybrid

Median found and false, over the donors that are not look-alike pairs
(SD1) and the units that are not "similar" (here):

| Run | SD1 dev | SD1 held-out | Template hybrid |
|---|---|---|---|
| production | 0.865/0.149 | 0.697/0.431 | 0.971/0.018 |
| MountainSort5 4.5 with seed floor 4.5, circus-omp | 0.850/0.139 | 0.747/0.327 | 0.972/0.012 |
| MountainSort5 4.5, peel, no shape floor | 0.908/0.200 | 0.803/0.185 | 0.954/0.014 |
| the same with seed floor 4.5 | 0.910/0.218 | 0.804/0.188 | 0.958/0.009 |

- On both hybrids peel has less false than circus-omp on most of the
  units where circus-omp's false is highest.
- On both, the shape floor costs found, much less here than on SD1, and
  with circus-omp it holds false down on both.
- On the SD1 hybrid the 4.5 seed let SD1's own units on group 9 keep more
  of their identity. Here, with the seed bank's snr floor at 5.0 as in
  the first SD1 runs, it lost three planted units. With the floor at 4.5
  it lost none, and with circus-omp no unit's found fell or false rose
  by more than 0.011 against production. On the SD1 hybrid, with peel,
  the floor of 4.5 moves no donor's found by more than 0.016.
- Here production is close to the best circus-omp variant and loses
  mostly the units whose size falls toward the floors. With the 4.5 seed
  at floor 4.5, peel and no shape floor, 13 units reach found 0.8 with
  false 0.1 (14 with peel's noise fit as signed off, above) against
  production's 10, with median found 0.013 lower. On
  SD1's held-out donors the same variant found more than production at
  either floor (0.80 against 0.70) with less false.
