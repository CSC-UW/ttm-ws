---
title: Bad periods in the seed and re-seed sorts
updated: 2026-12-15
---

# Bad periods in the seed and re-seed sorts

## Setting

`ttm-sort` (`docs/sorting_pipeline.md`) cuts a recording into 1800 s
windows. MountainSort5 sorts window 0, the seed: it whitens each
tetrode, detects events whose whitened amplitude crosses 4.5, and
clusters them. Its clusters with template snr 4.5 or more and 100 spikes
or more, with clusters of a tetrode whose templates have shift-cosine
0.95 or more merged, become the bank of templates. The shift-cosine of
two templates is their cosine at the best shift up to 10 samples. The
carry then matches the bank's templates in every window and admits or
rejects each fit. Of a unit's fits closer than 1.5 ms to each other only
the highest-scoring one is accepted; the others are refractory rejects.
A unit that accepted under 100 spikes in each of the last two windows it
was matched in is retired, that is, left out of the matching until the
next window whose index is a multiple of 6. Every twelfth window,
MountainSort5 sorts that window afresh (a re-seed), and a cluster joins
the bank if it passes the same snr and spike floors and its template's
shift-cosine to every template of its tetrode, the clusters just added
included, is under 0.8. Seed units are numbered from 0, re-seed units
from 2000.

Bad periods are per-tetrode intervals that `ttm-bad-periods` flags as
large non-neural signals, such as those of movement or handling. The
carry drops fits inside a tetrode's bad periods. Until 2026-12-15 the
seed and re-seed sorts read the window as recorded, bad periods included;
only the noise estimate in their snr left the bad periods out.

"The run" is a session's main sort (`sortings_carry/main`) as it stood
on 2026-12-15. An empty unit is a unit with no spike in the run. A unit
is like another when their templates have shift-cosine 0.8 or more, the
re-seed's bar. Tetrode TT1 is group 0 in the code and result files, TT2
group 1, and so on.

## Four versions of a re-seed

- A, as run: MountainSort5 on the window as recorded.
- B: MountainSort5 on the window with each tetrode's bad periods replaced
  by white Gaussian noise, independent on each wire, at each wire's level
  outside them (`ttm.bad_periods.MaskedPeriodsRecording`, 1 ms fade, noise
  seed 0).
- C: A's clusters with the spikes inside their tetrode's bad periods
  dropped; clusters left with no spike are left out.
- D: MountainSort5 on each tetrode's stretches clear of its bad periods,
  joined end to end, with the spike frames mapped back to the window.

On tetrodes without bad periods in the window all four are A's sort. All
four then go through the re-seed's floors and its 0.8 bar unchanged.

In the carry comparisons a unit added by B or C keeps its id from
`compare.py` plus 1000, and one added by D its id from `compare_cut.py`
plus 2000; A's keep the run's ids. B's 3023 and C's 3023 are therefore
different units, and ids below are always given with their version. A
spike of one version is unassigned under another when that other version
accepted no spike on the same tetrode within 0.3 ms. Spikes are compared
at the trough of their unit's template, since some templates of A and C
have their trough up to 52 samples from the nominal spike sample (first
line of `results/carry_ttm002_w85_86.txt`).

## Which windows had bad periods

`results/window_bad_seconds.txt` (`window_bad_seconds.py`), by data
directory:

- TTM-001-48H (`2026-05-27_09-07-52`): none.
- TTM-002-48H (`2026-09-24_09-03-22`): window 84 only, on seven
  tetrodes: TT1 288, TT3 292, TT4 209, TT13 87, TT14 342, TT15 156,
  TT16 307 s.
- TTM-003-48H (`2026-10-20_09-02-12`): 3 to 21 s on some tetrodes of the
  seed window and of windows 12 to 84; every tetrode in window 48.
- TTM-003-48H-2 (`2026-11-03_09-01-38`): window 60, TT16, 6 s.
- TTM-003-SD1 (`2026-11-07_09-29-59`): the seed window, TT13 and TT14,
  3 s each.

The seed sort was not re-run in this study. It reads its window as the
re-seeds do: as recorded before 2026-12-15, with the bad periods cut out
since. What cutting does to the seeds of TTM-003-48H and TTM-003-SD1,
whose seed windows had bad periods, was not measured.

## TTM-002-48H, the re-seed after window 84

The run's binary had been deleted, so window 84 was rebuilt
(`build_window.py`) with the run's per-wire offsets and gains of the
aligned median reference (`wire_timing.npz`), its dropped channels, its
periodic subtraction and its int16 scaling. MountainSort5 on the rebuilt
window gives the run's clusters with identical spike trains on TT14 and
TT2. A is the run's saved re-seed sort; the re-seed's floors and bar
applied to it give the run's number of additions on every tetrode, 47 in
all
(`results/compare_ttm002_w84.txt`).

| | A | B | C | D |
|---|---|---|---|---|
| Clusters | 175 | 111 | 83 | 91 |
| Units added | 47 | 11 | 11 | 6 |

Of A's 47 additions, 34 are empty units
(`results/run_units_ttm002.csv`, from the run's analyzer by
`run_units.py`): TT14 30, TT3 2, TT1 1, TT16 1. Their clusters had 0.986
to 1.000 of their spikes in bad periods. The other 13, each with the
addition of B, C and D on its tetrode that is most like it (shift-cosine
in parentheses; `run_additions.py`,
`results/run_additions_ttm002_w84.txt`):

| Run unit | Tetrode | Spikes in the run | ISI violations ratio | L-ratio | B | C | D |
|---|---|---|---|---|---|---|---|
| 2023 | TT4 | 115 | 0 | 15,378 | none | none | none |
| 2024 | TT4 | 23,824 | 0.201 | 211 | none | none | none |
| 2025 | TT10 | 136 | 0 | 1,381 | 3020 (1.00) | 3021 (1.00) | 4020 (1.00) |
| 2026 | TT12 | 27,134 | 0 | 12.4 | 3021 (1.00) | 3022 (1.00) | 4021 (1.00) |
| 2027 | TT13 | 98,227 | 0.006 | 31.7 | 3024 (0.38) | 3023 (0.99) | 4023 (0.33) |
| 2028 | TT13 | 137 | 0 | 31,141 | 3024 (0.10) | 3026 (0.39) | 4023 (0.11) |
| 2029 | TT13 | 24,307 | 0.196 | 373 | 3024 (0.96) | 3024 (0.98) | 4023 (0.97) |
| 2030 | TT13 | 22,523 | 0.114 | 60.6 | 3024 (0.35) | 3025 (0.65) | 4023 (0.33) |
| 2031 | TT13 | 35,579 | 0.046 | 149 | 3024 (0.32) | 3025 (0.49) | 4023 (0.30) |
| 2032 | TT13 | 118 | 0 | 28,959 | 3024 (0.43) | 3026 (0.52) | 4023 (0.44) |
| 2050 | TT14 | 57,697 | 0.035 | 75.1 | 3027 (0.42) | 3027 (0.18) | none |
| 2064 | TT15 | 38,224 | 0.198 | 14.1 | 3028 (0.91) | 3028 (0.91) | 4024 (0.87) |
| 2065 | TT15 | 16,622 | 0 | 117 | 3029 (0.99) | 3029 (1.00) | 4025 (0.99) |

Among the run's units not marked multi-unit with 1,000 spikes or more,
the median ISI violations ratio is 0.010 and the median L-ratio 1.9. 2025
and 2026 are on tetrodes without bad periods, so all four versions add
them. None of B, C and D adds a unit like 2024 or 2050.

C's 11 additions are A's clusters with their bad-period spikes dropped:
those of the run's 2025, 2026, 2027, 2029, 2030, 2032, 2064 and 2065,
and those of the empty units 2020 (TT1), 2051 (TT14) and 2066 (TT16),
with 110 to 269 spikes left. 2030's and 2032's clusters had 72 % and
57 % of their spikes in bad periods.

B also clusters its own noise: six clusters on five of the seven
tetrodes, 3,473 to 11,112 events each, 93 to 99.8 % of them inside the
replaced stretches, all with snr 0.35 to 1.68, so none is added
(`results/clusters_ttm002_w84.csv`). Why MountainSort5 keeps so many
events from the replacement noise was not traced. One untested possibility
is that noise independent on each wire and white up to 15 kHz, in a
binary band-passed to 300 to 6000 Hz, comes out louder than the real
noise after MountainSort5's whitening. Two of B's additions have
templates like empty units, from events nearly all outside the replaced
stretches (0.7 % and 0.14 % inside): B's 3023 on TT3 (shift-cosine 0.833
to the run's 2022) and B's 3030 on TT16 (0.958 to the run's 2066)
(`b_vs_run.py`, `results/b_vs_run_ttm002_w84.txt`).

D has no replaced stretch. Of its events on the seven tetrodes, 6 are
within 1 ms of a junction between two joined stretches, on either side
(`compare_cut.py`, `results/cut_ttm002_w84.txt`).

### Events MountainSort5 keeps

MountainSort5's scheme 2 keeps only the events its classifier assigns to
one of the clusters of its first phase rather than to a noise class made
of snippets spread evenly over the window (mountainsort5 0.5.9,
`schemes/sorting_scheme2.py`), so these are counts of events kept, not
of events detected. Events in clusters outside the bad periods (C's
count is A's with the bad-period spikes dropped; from
`results/clusters_ttm002_w84.csv` as events times one minus the fraction
inside, and `results/cut_ttm002_w84.txt`):

| Tetrode | C | B | D |
|---|---|---|---|
| TT1 | 58,681 | 113,405 | 119,797 |
| TT3 | 31,880 | 68,093 | 10,553 |
| TT4 | 77,338 | 95,830 | 107,815 |
| TT13 | 37,843 | 134,269 | 131,160 |
| TT14 | 26,913 | 83,568 | 87,280 |
| TT15 | 54,696 | 71,818 | 54,516 |
| TT16 | 15,056 | 35,265 | 31,294 |

MountainSort5 whitens each tetrode with a covariance taken from 20 random
0.5 s chunks of what it is given. The noise after that whitening, as
MAD / 0.6745, median over the wires, on 30 random 1 s stretches of the
window clear of the tetrode's bad periods (`whiten_check.py`,
`results/whiten_ttm002_w84.txt`):

| Tetrode | Bad s | As recorded | B | D |
|---|---|---|---|---|
| TT1 | 288 | 0.642 | 0.806 | 0.837 |
| TT3 | 292 | 0.888 | 0.897 | 0.927 |
| TT4 | 209 | 0.711 | 0.790 | 0.847 |
| TT13 | 87 | 0.813 | 0.813 | 0.801 |
| TT14 | 342 | 0.562 | 0.846 | 0.946 |
| TT15 | 156 | 0.834 | 0.826 | 0.849 |
| TT16 | 307 | 0.883 | 0.902 | 0.957 |

In units of this noise, the detection threshold as recorded is therefore
1.30, 1.19 and 1.68 times as high on TT1, TT4 and TT14 as with the bad
periods cut out, and 1.04, 0.99, 1.02 and 1.08 times on TT3, TT13, TT15
and TT16. On TT13 the whitening matrix is the same as recorded and in B
(no entry differs by 0.00005 of the largest), because none of the 20
chunks falls in a bad period there, yet B keeps 3.5 times as many events
outside the bad periods; there the difference comes from the first
phase's clusters and not from the whitening. On the other tetrodes the
two causes were not separated.

### Unit 2027

In the run, 2027 (TT13) has 98,227 spikes, ISI violations ratio 0.006,
L-ratio 31.7 and isolation distance 11.9 (medians over the run's units
not marked multi-unit with 1,000 spikes or more: 0.010, 1.9 and 15.7). Its cluster in A holds 32,065 events of window 84,
28,673 of them clear of bad periods (`check_2027.py`,
`results/check_2027_ttm002_w84.txt`). MountainSort5 reports these events
10 to 18 samples before their trough (quartiles; scheme 2 shifts each
event by its cluster's alignment offset), so they are compared at their
trough, the minimum over the four wires within 40 samples of the
reported time. At the trough, in MountainSort5's whitening of TT13, a
fraction 1.000 of them (to three decimals) is over 4.5, with median 7.24.

Of the 28,673, B's sort keeps 27,888 and D's 27,170: that many have an
event of that sort with its trough within 0.3 ms. Each sort puts most of
them in four clusters that hold 1.4 times as many other events in all:

| Version | Cluster | 2027's events | Events outside bad periods | Shift-cosine to the bank |
|---|---|---|---|---|
| B | 28 | 13,567 | 26,454 | 0.968 |
| B | 29 | 5,102 | 18,420 | 0.988 |
| B | 32 | 3,971 | 8,028 | 0.970 |
| B | 30 | 3,180 | 9,970 | 0.972 |
| D | 2 | 13,441 | 26,778 | 0.967 |
| D | 3 | 4,448 | 15,986 | 0.986 |
| D | 4 | 4,255 | 8,650 | 0.972 |
| D | 7 | 3,006 | 9,518 | 0.969 |

The last column is the highest shift-cosine to a template of TT13 in the
bank as it stood when the cluster was tested
(`results/clusters_ttm002_w84.csv`, where B's clusters are numbered 55
higher, and `results/clusters_D_ttm002_w84.csv`, 1,300,000 higher).
Every such cluster is over the 0.8 bar, so neither B nor D adds 2027; C
does (shift-cosine 0.99).

### Noise seed of B

B's sort was repeated with noise seeds 1 and 2 (`seed_check.py`,
`results/seed_check_ttm002_w84.txt`). B's additions on the seven
tetrodes, by whether that seed adds a unit with shift-cosine 0.92 or
more to them:

| B unit (seed 0) | Tetrode | Found with seeds 1 and 2 |
|---|---|---|
| 3022, 3023 | TT3 | both |
| 3024 | TT13 | both |
| 3029 | TT15 | both |
| 3030 | TT16 | both |
| 3027 | TT14 | seed 1 |
| 3028 | TT15 | seed 2 |
| 3025, 3026 | TT14 | neither |

D's four additions on these tetrodes are like B's 3022 (shift-cosine
0.995), 3024 (0.995), 3028 (0.922) and 3029 (0.997). It has nothing like
B's 3023 and 3030, which resemble empty units, or B's three TT14 units,
which not every noise seed adds.

### The next two windows

Banks A, B, C and D were each carried through windows 85 and 86, rebuilt
the same way (`build_windows.py`, `carry_compare.py`). A's window 85 has
the run's 8,344,916 fits, with the same frame, unit and outcome for each
(`results/carry_log_ttm002_w85_86.txt`). Accepted spikes and refractory
rejects over the two windows (`carry_analyze.py`,
`results/carry_ttm002_w85_86.txt`):

| Tetrode | A | B | C | D | Refractory rejects A / B / C / D |
|---|---|---|---|---|---|
| TT1 | 460,715 | 460,846 | 461,409 | 460,846 | 7,956 / 7,953 / 7,376 / 7,953 |
| TT3 | 212,399 | 220,170 | 212,399 | 220,855 | 80,059 / 31,059 / 80,059 / 31,033 |
| TT4 | 290,914 | 290,165 | 290,165 | 290,165 | 8,672 / 8,892 / 8,892 / 8,892 |
| TT13 | 467,673 | 469,219 | 470,003 | 469,069 | 12,965 / 15,285 / 11,477 / 15,315 |
| TT14 | 306,925 | 304,798 | 302,475 | 301,961 | 11,136 / 10,872 / 10,846 / 10,985 |
| TT15 | 197,820 | 198,134 | 194,904 | 194,979 | 2,138 / 2,110 / 2,061 / 2,047 |
| TT16 | 164,720 | 165,445 | 164,617 | 164,720 | 8,379 / 8,697 / 8,347 / 8,379 |

TT3 had one unit before the re-seed, 17. Under A it has 80,059 refractory
rejects against 212,399 accepted spikes (0.38). D's 4022 (like B's 3022)
accepts 56,162 spikes, of which unit 17 accepts 33,144 under A and 23,018
are unassigned under A, and TT3's refractory rejects fall to 31,033.

C's 3023 (2027's cluster) accepts 14,769 spikes. Under A, 11,266 of them
go to 2027. Under D, 6,279 go to unit 53, 2,609 to unit 51 and 1,225 to
D's 4023, and 2,884 are unassigned. C's 3025 (2030's cluster) accepts
11,660, of which under D 5,231 go to unit 51 and 4,435 are unassigned.
Of C's three units from the clusters of empty units, 3020 on TT1 accepts
3,620 spikes, of which under D 1,505 go to unit 4 and 1,675 are
unassigned; 3027 on TT14 accepts 1,633 and 3030 on TT16 none. B's 3023
and 3030, shaped like empty units, accept 143 and 163.

## TTM-003-48H, the re-seed after window 48

Every tetrode had 6 to 21 s of bad periods in window 48. The run's binary
is on disk, so the window was read from it
(`results/compare_ttm003_w48.txt`, `results/cut_ttm003_w48.txt`).

| | A | B | C | D |
|---|---|---|---|---|
| Clusters | 44 | 66 | 44 | 61 |
| Units added | 2 (TT13, TT15) | 2 (TT9, TT13) | 0 | 4 (TT4, TT5, TT7, TT15) |

B again clusters its replacement noise: seven clusters on TT2, TT14 and
TT16, 768 to 1,703 events each, 56 to 90 % inside the replaced
stretches, snr 0.47 to 3.36, none added
(`results/clusters_ttm003_w48.csv`). D has 2 events within 1 ms of a
junction.

A's two additions are the run's 2024 and 2025. Their clusters had 3.9 %
and 1.2 % of their spikes in bad periods. With those spikes dropped (C),
2024's cluster has snr 3.86 instead of 5.59, under the floor, and 2025's
has shift-cosine 0.899 to a carried unit instead of 0.783, over the bar.
B and D add no unit like either. B's TT13 addition has shift-cosine 0.66
to 2024 (`ttm003_additions.py`, `results/ttm003_additions.txt`), and D's
one TT13 cluster has 0.835 to a carried unit. B's TT15 clusters over the
snr floor all have 0.80 or more to a carried unit, and D's TT15 addition
has 0.24 to 2025. In the run (`results/run_units_ttm003.csv`):

| Run unit | Tetrode | Spikes | ISI violations ratio | L-ratio | Isolation distance | snr |
|---|---|---|---|---|---|---|
| 2024 | TT13 | 42,754 | 0.031 | 2.13 | 17.2 | 2.4 |
| 2025 | TT15 | 761,621 | 0.091 | 2.31 | 13.8 | 2.7 |
| Median | | | 0.011 | 0.92 | 20.7 | 4.7 |

The median is over the run's 85 units not marked multi-unit with 1,000
spikes or more (83 of them with an isolation distance).

The four banks were carried through windows 49 and 50
(`carry_compare_full.py`, `results/carry_ttm003_w49_50.txt`). These
replays start with no unit retired, so they also match the units the run
had retired, and A has 7,634,296 fits in window 49 against the run's
6,166,699 (1,157,519 accepted against 1,155,369;
`results/carry_log_ttm003_w49_50.txt`). Over the two windows:

- The run's 2024 (A) accepts 1,240 spikes, of which 812 are unassigned
  under C and D and 803 under B. The run's 2025 accepts 6,902, of which
  4,408 are unassigned under B and C and 4,403 under D. TT15 accepts
  0.9 % fewer spikes under B and C than under A.
- B's 3024 on TT9 accepts 1,028 spikes with 54 refractory rejects (0.053
  per spike); TT9's four other units with over 4,000 spikes have 28 to 64
  (0.003 to 0.015 per spike).
- D's 4025 (TT5) accepts 15,029 spikes, of which 10,440 are unassigned
  under A and 2,766 go to unit 15, with 99 refractory rejects. D's 4026
  (TT7) accepts 7,388, of which 3,329 are unassigned under A, with 19.
- D's 4027 (TT15) accepts 7,822 spikes with 1,176 refractory rejects;
  unit 56 accepts 3,378 of the 7,822 under A. Unit 56's refractory
  rejects fall from 6,723 (against 16,115 accepted) to 2,732.
- D's 4024 (TT4) accepts 106 spikes, with 42 refractory rejects.

None of D's four is like an addition of A, B or C. With 6 to 9 s cut from
TT4, TT5 and TT7, MountainSort5's clusters there changed enough to pass
the bar. That a re-seed's additions move with small changes to
MountainSort5's input in any version is conjecture from these two
windows.

## Outcome

Version D is adopted. Since 2026-12-15 `ttm-sort` sorts each tetrode with
bad periods in a seed or re-seed window on its stretches clear of them
(`seed_cut_bad_periods` in `ttm.carry.CarryParams`,
`ttm.carry.sort_window`), and leaves a tetrode with no such stretch out
of the sort. Of the four versions it alone gives MountainSort5 only
recorded data outside bad periods, so its whitening and clusters are
taken from the same data the carry admits. A and C keep the bad periods
in MountainSort5's input, and on TTM-003-48H both of A's additions owe
their admission to a few spikes inside them. B puts noise into
MountainSort5's input, and MountainSort5 clusters it. On TTM-002-48H, D's four additions on the
tetrodes with bad periods are like four of B's, three of which B finds
with all three noise seeds and one with two, and D has neither of B's two
units shaped like empty units.

What D does not add: TTM-002-48H's 2027, which of B, C and D only C
adds, and whose events D's sort puts in clusters like carried units;
TTM-002-48H's 2024 and 2050, which none of B, C and D adds; and on
TTM-003-48H the run's 2024 and 2025, which only A adds. On TTM-003-48H D
adds four units no other version adds; over windows 49 and 50 one of
them has 106 accepted spikes and 42 refractory rejects.

The same day `run_carry` stopped re-seeding after a recording's last
window, since units added there were never matched. TTM-001-48H (2028 to
2032) and TTM-002-48H (2067 to 2071), whose last window is 96, got five
each from the re-seed after it (`results/last_window_reseeds.txt`).

## Files

- `window_bad_seconds.py`: bad seconds in the seed and re-seed windows.
- `build_window.py`, `build_windows.py`: rebuild windows of a deleted
  int16 binary.
- `compare.py`: A, B and C of one re-seed (`clusters_ttm*.csv`).
- `compare_cut.py`: D of one re-seed (`clusters_D_*.csv`, `cut_*.txt`).
- `run_units.py`: a run's units and metrics from its analyzer
  (`run_units_*.csv`).
- `run_additions.py`, `explain.py`, `b_vs_run.py`, `ttm003_additions.py`:
  the run's additions against those of B, C and D.
- `whiten_check.py`: noise after MountainSort5's whitening.
- `check_2027.py`: unit 2027's events, and where B's and D's sorts put
  them.
- `seed_check.py`: B with another noise seed.
- `carry_compare.py` (rebuilt windows), `carry_compare_full.py` (a run's
  own binary), `carry_analyze.py`: the banks carried on.

Scratch outputs were under each session's
`sortings_carry/reseedfix_test/` on `/ssd-raid0` and were deleted.
