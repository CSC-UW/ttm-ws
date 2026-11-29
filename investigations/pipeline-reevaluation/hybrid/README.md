---
title: SD1 hybrid of the whole pipeline
updated: 2026-11-29
---

# SD1 hybrid of the whole pipeline

Real spikes of 16 sorted units from TTM-003-48H and TTM-003-48H-2 are added
to TTM-003-SD1's raw traces before any filtering, and the hybrid is sorted by
`ttm-sort` from the seed sort on, so every variant's filter, reference,
whitening, clustering, matching and admission meet them as they meet SD1's
own spikes (`docs/plans/2026-11-22_tetrode_pipeline_reevaluation.md`,
"Evidence"). The donors, the cut and the scoring rule below were fixed and
committed before any run was scored. Bulk files are under
`/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid/`.

## Donors and targets (`donors.py`, `donors.csv`)

Candidates are the units of the two main sorts that are not multi-unit, with
presence ratio at least 0.99, on tetrodes (groups) 3 to 11, with L-ratio at
most 0.6 and isolation distance at least 24: 31 units. Targets on SD1 are
groups 2, 15, 9 and 7 (dev) and 12, 1, 10 and 4 (held out). Groups 2, 12, 15
and 1 had no spikes during the live recording; 9, 7, 10 and 4 hold SD1's own
units.

- Groups 2 and 12 each get a look-alike pair: of the candidate pairs from
  different tetrode numbers (so different cells), the one whose templates,
  with the second's wires permuted to fit the first best, have the highest
  shift-cosine under the seed sort's merge threshold of 0.95 (0.950 and
  0.949). Same-tetrode pairs that the main sorts kept apart reach 0.94 to
  0.97.
- Every other target gets one candidate with SNR under the candidates'
  median (5.51) and one at or above it, drawn at random (seed 20261122),
  never from the target's own tetrode number and never two from one tetrode
  number, so no cell is planted twice on one tetrode and no donor lands on
  the tetrode where it lives.
- Each donor's four wires are permuted onto the target tetrode at random; the
  second of a pair follows the first.

## The cut (`cut.py`)

- Donor time from 24 h into the donor recording maps to SD1's frame 0, for
  the length of SD1 (5.03 h).
- The donor's raw store is high-passed at 150 Hz (Butterworth order 5, zero
  phase) and given its own main sort's aligned median reference, so its
  spikes keep every frequency up to the headstage's cutoff and are aligned
  as the donor's sort saw them. 150 Hz keeps the target's own 300 Hz
  high-pass from acting twice on the spikes.
- A donor spike (an accepted spike of the main sort) is used when
  `[frame - 70, frame + 100)` meets neither a bad period of its tetrode nor
  a laser pulse (onset to 100 ms after offset). Overlapping cuts of one unit
  are merged, so a burst is one segment and no spike is added twice. Each
  segment is tapered over 40 samples at each end, permuted onto the target
  wires, padded and shifted on each target wire by minus SD1's wire shift
  for the window it starts in, so SD1's alignment puts it back.
- A segment carries everything the donor tetrode recorded around the spike:
  its noise and pieces of neighbouring cells' spikes.
- Truth is the donor's accepted spikes whose frame lies in the untapered part
  of a segment, moved to SD1 frames.

## The hybrid binary (`inject.py`, `build.py`)

`InjectedRecording` adds the segments to SD1's raw store (without the main
sort's dropped channel); `build.py` then runs exactly the steps of
`ttm-sort`'s binary stage (`preprocess_for_sorting` with the band asked for,
`quantize_int16`) with SD1's own wire timing, not one re-estimated on the
hybrid. The stages from the seed sort on are `ttm-sort` itself, with
`--binary` and the run directory on `/Volumes/scratch`, SD1's pulse table,
`--no-pulse-relax` and SD1's bad periods, as for SD1's real sorts.

## Scoring rule (`score.py`)

- Scored time: from 0.1 s after the start to 0.1 s before the end, in the
  carry windows asked for, outside the target tetrode's bad periods. Sorted
  spikes are the carry's accepted fits; its other fits only explain misses.
- For a planted unit u and a sorted unit s on u's target tetrode: the lag
  from -15 to 15 samples at which most planted spikes have a spike of s
  within 3 samples; then M(u, s) is the number of planted spikes with a spike
  of s within 10 samples of that lag, one to one.
- b(u) is the sorted unit with the largest M. With n planted spikes and N
  spikes of b: found is M(u, b) / n and false is (N - M(u, b)) / n, always
  reported together. Split is the share of u's spikes found by other units,
  with the number of those holding 5 % or more. Merged lists the other
  planted units holding 5 % or more of b's spikes. Native is b's share that
  matches no planted unit. For the spikes b missed: the share b fitted and
  rejected, by reason, and the share another unit took.
- A look-alike pair is kept apart when its two units have different b and
  each b holds under 20 % of the other planted unit's spikes.
- With a run of SD1 without donors (`--baseline`), each of its units on the
  target tetrodes is matched to its best hybrid unit, to see what planting
  did to SD1's own units.
- Held-out donors and tetrodes are scored only with `--held`, once the
  variants to compare are settled on the dev set.

## Limits

Truth is only as good as the donor sort, which misses small spikes, so
bursts are tested too kindly. The pieces of the donor tetrode's other cells
that come with each segment are not in the truth; they can be sorted as new
units or add to false. Where a segment lies, the target's noise has the
donor's added to it: the two donors' segments on one target tetrode cover
16 to 28 % of its samples (sum of the two; `cut.log`). Over SD1's 5.03 h
the donors plant 63,542 to 626,631 spikes each; donor spikes left out for
bad periods and pulses are 0.01 to 0.34 % of each donor's.

The added noise biases the shape rule against planted spikes, so the
hybrid overstates what that rule costs and favours variants without it. In
window 0 of `h5_bp/cx`, fits with snr 6 to 14 at a planted spike have a
median residual energy 1.3 to 2.0 times that of SD1's own fits on the same
tetrode, and 4.5 and 7.5 times on groups 1 and 15 (group 2 has no SD1 fits
there; `shape_bias_resid.py`). At snr 6 to 14, the donors' fits in their
home sorts (window 48) fall under the cosine of 0.5 in 0 to 7 % of cases;
planted, 0.1 to 98 % (d02 96 %, d03 98 %, d10 69 %, d11 34 %;
`shape_bias_home.py`). SD1's own fits there fall under it in 1.7 % of
cases at snr 6 to 8 and almost never above (`shape_bias_planted.py`).

## Checks

On the first minute, with both bands, the hybrid's processed traces minus
SD1's (same steps, no donors), averaged at each donor's planted spikes,
match the donor's own processed spikes with the target's filter applied:
cosine 0.993 to 0.9997, least-squares scale 0.95 to 1.02 (the taper lowers
the segment's ends), and no wire more than 0.3 sample off.

Each planted spike carries the donor's noise on top of SD1's, so it is
noisier than a native spike of the same size, and found is lower than it
would be for such a unit; every variant meets the same planted spikes.

## Admission replayed (`readmit_floors.py`)

A finished carry's fits and scores are given again to `ttm.carry.admit`
with other floors; the templates stay the run's, so the floors' effect on
the template updates is not included. With the run's own floors the replay
gives back every saved reason.

## First results: SD1's first 2 h, dev set (`results_h2_dev.csv`)

`runs.sh h2 7200` built the hybrid of SD1's first 7200 s (carry windows 0
to 3) in both bands and sorted each with circus-omp (seed and carry) and
then peel on that run's seed bank and whitening (`peel-e8` at 300 to 6000
Hz, `peel-e0` high-pass only). Found and false per planted unit, as
found/false, with the production floors:

| Run | d07 | d04 | d05 | d02 | d03 |
|---|---|---|---|---|---|
| 300-6000, circus-omp | 0.86/0.03 | 0.84/0.13 | 0.91/0.14 | 0.95/0.21 | 0.82/0.10 |
| 300-6000, peel | 0.60/0.01 | 0.59/0.06 | 0.81/0.08 | 0.93/0.19 | 0.80/0.08 |
| high-pass, circus-omp | 0.67/0.02 | 0.70/0.12 | 0.87/0.08 | 0.95/0.16 | 0.82/0.06 |
| high-pass, peel | 0.41/0.01 | 0.45/0.08 | 0.73/0.05 | 0.89/0.13 | 0.67/0.03 |

- In every run the look-alike pair on group 2 is one unit, and the seed
  sort made it so: MountainSort5 gave one cluster on that tetrode, holding
  42 % of d00's and 79 % of d01's spikes in window 0, before the merge at
  cosine 0.95.
- d06, the smallest donor (SNR 3.6 in its own sort), never became a unit
  (found 0.03 to 0.06).
- SD1's own units on group 9 lost their identity where two donors were
  planted: of its five units in `main`, two have agreement 0.01 and 0.08
  with their best hybrid unit, and the hybrid run has four units there,
  two of them the donors'. On group 15, the three high-pass units of the
  periodic bursts have no counterpart in the hybrid (agreement at most
  0.005).
- Most of what the runs miss of d07, d04, d05, d02 and d03 are fits the
  shape rule (cosine 0.5) rejected: 3 to 24 % of the planted spikes with
  circus-omp and 4 to 43 % with peel, more on the high-pass band than at
  300 to 6000 for each of them.

With the shape rule replayed at lower floors:

| Run, shape floor | d07 | d04 | d05 | d02 | d03 |
|---|---|---|---|---|---|
| 300-6000, circus-omp, 0.4 | 0.94/0.05 | 0.92/0.18 | 0.96/0.29 | 0.97/0.50 | 0.88/0.22 |
| 300-6000, circus-omp, none | 0.94/0.05 | 0.93/0.18 | 0.97/0.32 | 0.97/1.15 | 0.90/0.45 |
| 300-6000, peel, none | 0.89/0.02 | 0.84/0.09 | 0.95/0.15 | 0.97/0.35 | 0.91/0.26 |
| high-pass, circus-omp, 0.4 | 0.90/0.04 | 0.88/0.17 | 0.95/0.22 | 0.98/0.44 | 0.91/0.15 |
| high-pass, circus-omp, none | 0.91/0.04 | 0.89/0.17 | 0.97/0.29 | 0.98/1.76 | 0.93/0.62 |
| high-pass, peel, none | 0.83/0.02 | 0.80/0.12 | 0.95/0.15 | 0.97/0.44 | 0.91/0.18 |

- Peel's false hardly changes between a shape floor of 0.3 and none
  (`results_h2_dev.csv`); circus-omp's rises without the floor, most on
  group 15, where the bursts are.
- At 300 to 6000 Hz without the shape rule, peel finds more than
  circus-omp with the production floor at about the same false on d07
  (0.89/0.02 against 0.86/0.03) and d05 (0.95/0.15 against 0.91/0.14),
  and as much with less false on d04 (0.84/0.09 against 0.84/0.13). On
  d02 and d03 it lies between circus-omp's floors of 0.5 and 0.4 (d02
  0.97/0.35 against 0.95/0.21 and 0.97/0.50; d03 0.91/0.26 against
  0.82/0.10 and 0.88/0.22).
- Without the shape rule, peel finds less on the high-pass band than at
  300 to 6000 on d07 and d04, and the same on d05, d02 and d03.

Carried with the shape rule off (`runs_params.sh`, `param_sort.py`), peel
gives what the replay gave: found equal on every donor to 0.02, false
higher by up to 0.05 on d02 and d03 (300 to 6000) and up to 0.10
(high-pass). With the template update off as well (blend 0), found
changes by at most 0.01 and false by at most 0.04 over these 2 h, apart
from d06's false (6.13 against 5.88).

## Seed sorters (`runs_seed.sh`, `../seed_sort.py`)

On the 300 to 6000 hybrid, with the production carry (circus-omp, shape
floor 0.5), found/false:

| Seed | d00 | d01 | d07 | d04 | d05 | d02 | d03 | d06 |
|---|---|---|---|---|---|---|---|---|
| MountainSort5, threshold 5.5 (production) | 0.79/5.05 | 0.94/0.38 | 0.86/0.03 | 0.84/0.13 | 0.91/0.14 | 0.95/0.21 | 0.82/0.10 | 0.06/8.55 |
| MountainSort5, threshold 4.5 | 0.79/5.09 | 0.94/0.40 | 0.80/0.02 | 0.85/0.03 | 0.93/0.15 | 0.94/0.21 | 0.79/0.11 | 0.05/8.91 |
| MountainSort5 on the carry's whitening | 0.81/5.16 | 0.94/0.42 | 0.84/0.03 | 0.84/0.04 | 0.93/0.15 | 0.00/0.00 | 0.00/0.00 | 0.05/8.82 |
| Kilosort 4 | 0.60/4.73 | 0.88/0.33 | 0.14/0.70 | 0.05/0.59 | 0.89/0.19 | 0.96/0.53 | 0.90/0.25 | 0.02/6.43 |

- No seed keeps the look-alike pair apart, though the pair can be told
  apart: on the carry's whitened traces their mean waveforms have cosine
  0.83 (norms 26 and 35), and a linear discriminant on 12 principal
  components of 2,000 spikes of each tells them apart with 5-fold
  accuracy 0.963 in both bands.
- The discriminant is told which donor each spike came from. Without
  labels, on the same 12 components of the same 4,000 isolated spikes
  (`pair_cluster.py`, 300 to 6000 Hz), isosplit6, the clustering
  MountainSort5 uses, separates them with agreement 0.952 to 0.958 over
  three row orders, SpikeInterface's isosplit 0.861 to 0.896 over three
  seeds, and a Gaussian mixture told there are two 0.953. isosplit6's
  result depends on row order: with the rows grouped by donor it returned
  one cluster. Snippet norm alone separates them at 0.74. Since the
  clustering step separates the pair on features fitted to the pair,
  MountainSort5's merge points to what it clusters (its snippets,
  whitening and its 12 components over all of the tetrode's events) rather
  than to the merge test; which of these is not tested.
- Those snippets are cut at each donor's planted time, which is where the
  donor's own sort placed each spike against its own template. Cut where
  MountainSort5 placed them, inside its cluster, the discriminant reaches
  0.82 (`pair_alignment.py`, "A split test on the seed clusters" below).
- The held-out pair (d08, d09, checked after the held-out scoring, with
  no variant chosen on it) is harder: the discriminant reaches 0.849,
  isosplit6 returns one cluster in all three row orders, SpikeInterface's
  isosplit one cluster (or one of 26 spikes) and the two-component mixture
  0.557.
  MountainSort5 gave d08's cluster 61 % of d08's window-0 spikes and 27 %
  of d09's, and spread d09 over three clusters (12, 27 and 10 %).
- No seed finds d06; no MountainSort5 cluster holds more than 7 % of its
  spikes.
- With threshold 4.5 SD1's units on group 9 keep more of their identity
  (agreement with `main` 0.47, 0.11, 0.26, 0.82 and 0.51 against 0.43,
  0.01, 0.08, 0.58 and 0.19) and d04's unit no longer takes their spikes.
- MountainSort5 on the carry's whitening put d02 and d03 into one cluster
  of 165,507 spikes, which the seed's floors then dropped, leaving group
  15 without units.
- Kilosort 4 (`ttm.tracking.sort_chunk_ks4`, one pass over all channels)
  returned 98 clusters, of which 30 passed the seed's floors; it merged
  d04 into d05's unit and split d03 over five units.

Three more seed sorters, same carry:

| Seed | d00 | d01 | d07 | d04 | d05 | d02 | d03 | d06 |
|---|---|---|---|---|---|---|---|---|
| MountainSort5, snippets 30 + 60 samples, 6 PCs per channel | 0.79/5.04 | 0.94/0.38 | 0.85/0.09 | 0.83/0.14 | 0.91/0.13 | 0.97/0.32 | 0.86/0.29 | 0.02/7.13 |
| Tridesclous2, no preprocessing | 0.80/5.04 | 0.94/0.38 | 0.27/0.61 | 0.40/0.69 | 0.71/1.13 | 0.94/0.20 | 0.77/0.21 | 0.03/6.67 |
| Lupin, no preprocessing | 0.80/5.07 | 0.94/0.39 | 0.00/0.00 | 0.00/0.00 | 0.00/0.00 | 0.94/0.22 | 0.76/0.21 | 0.00/0.00 |

Tridesclous2 and Lupin were run without their own preprocessing, which
would have taken a median reference over the tetrode's four wires, and so
also without whitening; their seed banks had 23 and 10 units against
MountainSort5's 54, and Lupin left groups 7 and 9 without units.

## The two changes together

MountainSort5 at threshold 4.5 for the seed and peel without the shape
floor for the carry (`runs_params.sh` with `SEEDRUN=seed_ms5-t45`), at 300
to 6000 Hz:

| Run | d00 | d01 | d07 | d04 | d05 | d02 | d03 | d06 |
|---|---|---|---|---|---|---|---|---|
| production | 0.79/5.05 | 0.94/0.38 | 0.86/0.03 | 0.84/0.13 | 0.91/0.14 | 0.95/0.21 | 0.82/0.10 | 0.06/8.55 |
| MountainSort5 4.5, peel, no shape floor | 0.83/5.34 | 0.94/0.47 | 0.90/0.02 | 0.84/0.02 | 0.95/0.15 | 0.97/0.49 | 0.90/0.30 | 0.04/6.95 |

SD1's own units on group 9 keep the agreement the 4.5 seed gave them
(0.44, 0.09, 0.30, 0.73, 0.47). The added false is on group 15: of the
49,043 spikes of d02's unit that match no d02 spike, 32 % lie within 0.5
ms of a d03 spike, 31 % within 5 ms of a d02 spike, 7 % within 2.5 ms of
one of the periodic bursts, and 38 % near none of these; and 60 % of
d03's spikes are also found by other units (36 % in production).

## Coincident spikes of two units

Share of accepted spikes with an accepted spike of another unit of the
same tetrode within 0.5 ms, windows 0 to 3, with the share expected from
the units' rates if they fired independently in brackets:

| Run | group 3 | group 4 | group 10 | group 15 |
|---|---|---|---|---|
| SD1 `main` | 0.141 (0.052) | 0.100 (0.045) | 0.102 (0.058) | one unit |
| SD1 `peel` | 0.094 (0.039) | 0.073 (0.029) | 0.072 (0.038) | one unit |
| hybrid, production | 0.142 (0.052) | 0.168 (0.068) | 0.163 (0.063) | 0.364 (0.064) |
| hybrid, MountainSort5 4.5 and peel, no shape floor | 0.130 (0.046) | 0.128 (0.051) | 0.181 (0.067) | 0.545 (0.089) |

`group_refractory.py` gives the lower-snr spike of each such pair a new
reason (6). It lowers false on group 15 (d02 0.49 to 0.24, d03 0.30 to
0.20 with the two changes) but loses found, most of it d03's (0.90 to
0.74) and d04's (0.84 to 0.81), because the higher-snr fit of a pair is
often the wrong unit's.

## The two changes on SD1 itself

`seed_ms5-t45` (MountainSort5 at 4.5 on `main`'s binary) and
`t45_peel_cos0` (peel-e8, no shape floor, on that seed bank) in SD1's
`sortings_carry/`, against `main`, accepted spikes in millions:

| Run | TT1 | TT2 | TT3 | TT4 | TT5 | TT6 | TT7 | TT8 | TT9 | TT10 | TT11 | TT12 | TT13 | TT14 | TT15 | TT16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `main` | 0.414 | 0.243 | 0 | 1.507 | 1.048 | 0.258 | 0.658 | 0.565 | 0.502 | 1.031 | 1.498 | 1.175 | 0.015 | 0.009 | 2.152 | 0.048 |
| `t45_peel_cos0` | 0.472 | 1.307 | 0.011 | 1.372 | 0.847 | 0.155 | 0.515 | 0.424 | 0.394 | 0.856 | 1.201 | 1.096 | 0.013 | 0.029 | 2.197 | 0 |

- 46 units against 39. TT2, which had no spikes in the live recording, has
  four units against one, three of them at 12.5 to 31.5 Hz with mean
  peaks of 180 to 212 counts against a spread of 36 to 53 counts at the
  peak; two of those three lock to the 20.07 Hz bursts (resultant 0.37
  and 0.30 in the first 300 s). TT14 has three units against one, TT15
  five against two.
- Replayed with shape floors of 0.3 and 0.4, TT2 keeps 1.307 and 1.238 M
  spikes, so the added units come from the seed, not from the missing
  floor. On the hybrid, a floor of 0.3 changes found and false by at most
  0.01; 0.4 lowers found by up to 0.03 and d03's false from 0.30 to 0.24.
- On the live tetrodes TT4 to TT12, refractory rejections per 100
  accepted spikes fall on six of nine (TT8 6.52 to 2.88, TT12 3.72 to
  1.39) and rise on TT7, TT9 and TT10. The candidate's units are mostly
  subsets of `main`'s (80 to 99 % of the best-matching candidate unit's
  spikes in the `main` unit for 18 of `main`'s 31 units there). It merges `main`'s
  units 14 and 15 on TT7, as the high-pass sort did, and 21 and 22 on
  TT10, and has nothing for `main`'s unit 27 on TT11 (L-ratio 9.0).

## All of SD1, dev and held-out (`runs_h5.sh`, `results_h5.csv`)

The hybrid of all 5.03 h, carried with the 2 h runs' seed banks; windows 0
to 3 reproduce the 2 h runs' accepted counts exactly. The held-out donors
and tetrodes were first scored here, with the three variants already
chosen on the dev set, and a second time for the seed floor below.
Found/false:

| Donor | Split | Production | MountainSort5 4.5, peel, no shape floor, 300-6000 | Same, high-pass |
|---|---|---|---|---|
| d07 | dev | 0.88/0.03 | 0.92/0.02 | 0.81/0.21 |
| d04 | dev | 0.80/0.16 | 0.78/0.02 | 0.76/0.02 |
| d05 | dev | 0.90/0.14 | 0.94/0.14 | 0.95/0.15 |
| d02 | dev | 0.96/0.19 | 0.97/0.38 | 0.97/0.48 |
| d03 | dev | 0.85/0.13 | 0.90/0.26 | 0.91/0.24 |
| d06 | dev | 0.05/7.41 | 0.04/5.85 | 0.04/7.43 |
| d10 | held | 0.69/1.13 | 0.73/0.50 | 0.84/0.76 |
| d11 | held | 0.93/0.02 | 0.99/0.05 | 0.99/0.08 |
| d12 | held | 0.67/0.43 | 0.91/0.01 | 0.45/0.00 |
| d13 | held | 0.80/0.44 | 0.87/0.22 | 0.86/0.23 |
| d14 | held | 0.27/3.16 | 0.31/2.98 | 0.30/2.89 |
| d15 | held | 0.71/0.19 | 0.71/0.15 | 0.68/0.16 |

Medians over the six donors of each split that are not look-alike pairs,
found and false: dev 0.865 and 0.149 (production), 0.908 and 0.200
(300-6000), 0.861 and 0.222 (high-pass); held-out 0.697 and 0.431, 0.803
and 0.185, 0.760 and 0.197.

- The held-out look-alike pair on group 12 (d08, d09) is one unit in all
  three, as the dev pair is.
- d04's found falls over the hours in all three (window 0 to window 10:
  0.86 to 0.68 in production, 0.87 to 0.57 at 300 to 6000 and 0.87 to
  0.55 high-pass); with the two changes, other units take 7 % of its
  spikes against 0.2 % in production.
- On the high-pass band the seed gave group 7 one unit, which took d07
  and SD1's own unit together (false 0.21), and d12's spikes went mostly
  to other units (found 0.45, split 0.84).

## The seed floor at 4.5 (`runs_seedfloor.sh`, `results_h5_seedfloor.csv`, `sd1_units.py`)

On the template hybrid the seed bank's snr floor of 5.0 dropped clusters
that MountainSort5 at 4.5 had made cleanly (`../template_hybrid/README.md`).
`runs_seedfloor.sh` rebuilds the 4.5 seed with the floor at 4.5 from the
same MountainSort5 sort (`seed_ms5-t45s45`, whose whitening is identical
to `seed_ms5-t45`'s), carries the hybrid with peel-e8 and no shape floor
and with circus-omp and the floor of 0.5, and carries SD1 itself with
peel-e8 and no shape floor. These two variants are the second scoring of
the held-out donors.

The hybrid's seed bank has 62 units against 61. The added unit is on
group 7, with 33,010 accepted spikes, 18 % of them within 10 samples of
a d07 spike; production carries two units like it there (55,051 and
58,137 spikes, 18 and 17 %). Found/false:

| Donor | Split | Production | MountainSort5 4.5, peel, no shape floor | Same, seed floor 4.5 | MountainSort5 4.5, seed floor 4.5, circus-omp |
|---|---|---|---|---|---|
| d07 | dev | 0.88/0.03 | 0.92/0.02 | 0.92/0.02 | 0.88/0.04 |
| d04 | dev | 0.80/0.16 | 0.78/0.02 | 0.77/0.02 | 0.79/0.04 |
| d05 | dev | 0.90/0.14 | 0.94/0.14 | 0.94/0.14 | 0.92/0.14 |
| d02 | dev | 0.96/0.19 | 0.97/0.38 | 0.97/0.38 | 0.96/0.20 |
| d03 | dev | 0.85/0.13 | 0.90/0.26 | 0.90/0.29 | 0.82/0.13 |
| d06 | dev | 0.05/7.41 | 0.04/5.85 | 0.04/5.68 | 0.04/7.22 |
| d10 | held | 0.69/1.13 | 0.73/0.50 | 0.74/0.49 | 0.78/0.84 |
| d11 | held | 0.93/0.02 | 0.99/0.05 | 0.99/0.05 | 0.95/0.01 |
| d12 | held | 0.67/0.43 | 0.91/0.01 | 0.92/0.01 | 0.71/0.09 |
| d13 | held | 0.80/0.44 | 0.87/0.22 | 0.87/0.21 | 0.82/0.46 |
| d14 | held | 0.27/3.16 | 0.31/2.98 | 0.33/3.02 | 0.28/3.17 |
| d15 | held | 0.71/0.19 | 0.71/0.15 | 0.72/0.16 | 0.72/0.19 |

Medians over the six donors of each split that are not look-alike pairs,
found and false: dev 0.910 and 0.218 (peel, seed floor 4.5) against 0.908
and 0.200 at floor 5.0, and 0.850 and 0.139 (circus-omp, seed floor 4.5)
against production's 0.865 and 0.149; held-out 0.804 and 0.188 against
0.803 and 0.185, and 0.747 and 0.327 against 0.697 and 0.431.

- With peel, the floor moves no donor's found by more than 0.016 and no
  donor's false by more than 0.036 (d03, 0.257 to 0.293), apart from
  d06's (5.85 to 5.68).
- With circus-omp, against production, found changes by -0.021 (d03) to
  0.092 (d10), and false falls by 0.29 on d10, 0.33 on d12 and 0.12 on
  d04 and rises by at most 0.027 on the donors that are not look-alike
  pairs.
- Both look-alike pairs stay one unit, and the count of donors with found
  0.8 or more and false 0.1 or less is the same as at floor 5.0 (dev 1,
  held-out 2 with peel and 1 with circus-omp).

On SD1, `seed_ms5-t45s45` keeps all 65 of MountainSort5's clusters and
has 54 units after merging (59 and 46 at floor 5.0). Units carried per
tetrode:

| Run | TT1 | TT2 | TT3 | TT4 | TT5 | TT6 | TT7 | TT8 | TT9 | TT10 | TT11 | TT12 | TT13 | TT14 | TT15 | TT16 | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `main` | 2 | 1 | 0 | 3 | 4 | 4 | 3 | 1 | 2 | 5 | 6 | 3 | 1 | 1 | 2 | 1 | 39 |
| `t45_peel_cos0` | 1 | 4 | 1 | 3 | 5 | 4 | 2 | 1 | 2 | 4 | 5 | 5 | 1 | 3 | 5 | 0 | 46 |
| `t45s45_peel_cos0` | 2 | 5 | 4 | 3 | 5 | 4 | 2 | 1 | 2 | 5 | 5 | 5 | 1 | 3 | 6 | 1 | 54 |

Accepted spikes in millions for `t45s45_peel_cos0`, in the order of the
table above: 0.499, 1.339, 0.012, 1.370, 0.848, 0.156, 0.513, 0.427,
0.377, 0.884, 1.185, 1.089, 0.013, 0.028, 2.215, 0.040 (10.996 in all,
against 10.889 at floor 5.0 and 11.122 in `main`).

- Three of the eight added units are units of `main` that the floor of
  5.0 lost: TT1's second unit (the new unit holds 0.49 of `main`'s unit
  1 and has 0.77 of its spikes in it), TT16's unit (0.59 and 0.70), and
  on TT10 `main`'s units 21 and 22, which the floor of 5.0 merged, are
  apart again (0.64 and 0.82, 0.80 and 0.52).
- Three are on TT3, which has no unit in `main`, with 182, 191 and 314
  spikes over the 5 h. One is a fifth unit on TT2 at 0.3 Hz (5,084
  spikes, mean peak 165 counts against a spread of 58). TT2's three
  units at 12 to 32 Hz are there at both floors, and two of them still
  lock to the 20.07 Hz bursts (resultant 0.37 and 0.31).
- The last is on TT15. Most of `main`'s unit 37 there (intervals under
  3 ms 0.166, resultant 0.34) was one unit at floor 5.0 (0.67 of it, with
  0.83 of that unit's spikes in it) and is two at floor 4.5: a unit
  aligned 7 samples later holds 0.45 of it and has 0.87 of its spikes in
  it (resultant 0.34), and a unit at lag 0 holds 0.26 and has 0.79
  (resultant 0.38).
- On TT4 to TT12, 20 of `main`'s 31 units have a best match with 80 to
  99 % of its spikes in the `main` unit, against 18 at floor 5.0.

`sd1_units.py` reproduces the counts, sizes and resultants in "The two
changes on SD1 itself". It matches each `main` unit to a unit of the
other run at the lag (-15 to 15 samples) where most of their spikes
coincide; against matching at lag 0 within 5 samples this changes no
share there by more than 0.04, and finds the TT15 unit aligned 7
samples later, which matching at lag 0 misses.

## A split test on the seed clusters (`../split_test.py`, `pair_alignment.py`)

Each MountainSort5 cluster of a seed sort with 100 spikes or more is
clustered again on its own spikes: 10 principal components of up to 2,000
of its snippets on the carry's whitened traces, isosplit6 in three row
orders, and every spike given the nearest subcluster. Subclusters under 5 %
of the cluster are not counted. Outputs are in
`/Volumes/scratch/gfindlay/ttm_pipeline_reeval/split_test/`.

| Seed | Clusters | Split | Split in all three row orders |
|---|---|---|---|
| this hybrid, production (`h2_bp/cx`) | 59 | 2 | 1 |
| the template hybrid, production (`template_hybrid/cx`) | 76 | 4 | 2 |
| SD1 `main` | 46 | 1 | 1 |

- The cluster that holds the dev pair on group 2 (50,322 spikes, with 0.43
  of d00's window-0 spikes and 0.80 of d01's) is not split, nor with
  10,000 or all of its spikes, with 3, 5 or 12 components, or with only
  the spikes that have no other spike of the cluster within 2 ms. Nor is
  the 4.5 seed's cluster there (63,878 spikes, 0.64 and 0.89), in any of
  the same settings. d00's spikes are 9 and 10.5 % of the two clusters.
- The held-out pair is not one cluster to split: d08 is mostly in one
  (purity 0.89) and d09 is spread over three, as above.
- What it does split: on this hybrid, a 2,467-spike cluster on group 7
  into 74 and 26 %, the second with purity 0.86 for d07, and an 806-spike
  cluster on TT15 into three; on the template hybrid, a 1,312-spike
  cluster on TT12 with a 16 % subcluster of purity 0.99 for GT18, a
  4,606-spike cluster on TT4 into two subclusters that are both GT12
  (purity 0.87 and 0.96, mean waveforms at cosine 0.93), so one planted
  unit in two, and two clusters on TT15 of 135 and 564 spikes in one or
  two of the three orders; on SD1, an 833-spike cluster on TT15 into
  three.

`pair_alignment.py` takes the spikes of the dev pair's cluster that d00
alone or d01 alone holds and cuts them at four times. With 2,000 d01
spikes and 2,000 or 222 d00 spikes (d00 at 50 or 10 %), in three random
draws, the linear discriminant's 5-fold accuracy on 10 components and what
isosplit6 makes of them:

| Snippets cut at | Discriminant, d00 50 % | isosplit6, d00 50 % | Discriminant, d00 10 % | isosplit6, d00 10 % |
|---|---|---|---|---|
| MountainSort5's spike time | 0.82 to 0.83 | one cluster | 0.89 to 0.91 | one cluster |
| the trough of the cluster's peak wire | 0.81 | one cluster | 0.90 | one cluster |
| aligned to the cluster's mean waveform | 0.84 | one cluster | 0.90 | one cluster |
| the donor spike's planted time | 0.955 to 0.963 | two clusters, agreement 0.50 to 0.53, 0.84 to 0.90 or 0.95 by draw | 0.97 to 0.98 | one cluster |

With d00 at 10 %, 0.90 is what calling every spike d01 scores. Aligned to
the cluster's mean waveform, d00's spikes sit a median of 1 sample after
their planted times (sd 2.3) and d01's 1 sample before (sd 1.7).

- The 0.96 that `pair_cluster.py` measured needs each spike cut at its own
  donor's time. Conjecture: telling the pair apart takes aligning each
  spike to its own unit's template, which a matcher does with both
  templates and a clustering of one cluster's snippets cannot.
