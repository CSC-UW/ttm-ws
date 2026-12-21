---
title: Random spikes in the seed templates
updated: 2026-12-21
---

# Random spikes in the seed templates

## Setting

`ttm-sort`'s seed (`docs/sorting_pipeline.md`, step 4) sorts the first
1800 s window with MountainSort5, takes each cluster's template and snr,
keeps clusters with snr 4.5 or more and 100 spikes or more, and merges
clusters of a tetrode whose templates have shift-cosine 0.95 or more
(the cosine at the best shift up to 10 samples). Each re-seed (step 6)
takes templates and snr the same way and adds a cluster that passes the
floors when its template's shift-cosine to every template on its
tetrode, those the re-seed has just added included, is under 0.8 (the
bar below). Until f92c627 a template was the mean of up to 500 spikes of
its cluster drawn at random (`ttm.carry.unit_templates`), and the snr
was read on the channel where the negative peak of the mean of up to 100
random spikes was largest (`ttm.sorting.group_main_channel_indices`).
SpikeInterface draws each of the two samples from its own generator,
seeded once, which takes every cluster's sample in turn in the order of
the sorting, tetrode by tetrode. A cluster with no more spikes than the
sample size takes them all.

The question came up when the seed of TTM-003-48H was sorted again with
its bad periods cut out (`seed_cut_bad_periods`, since 2026-12-15): 9 s
of the seed window are bad on TT3 and 3 s on TT15
(`results/window0_bad.txt`), yet the bank changed on tetrodes with none.

## What was compared

For this study MountainSort5 was run only to make the two cut seed
sorts, at 2114195, each with its bank from 500 random spikes:
TTM-003-48H's by `ttm-sort all --run cut` (the cut run, stopped after
its seed and deleted after `run.sh` ran), TTM-003-SD1's by
`sd1_seed.py`. The re-sort of TTM-003-48H started on 2026-12-16 at
f92c627 (`sortings_carry/resort`) made its own. The other seed banks
were rebuilt from a seed sort on disk with `rebuild_seed.py`, either
with 500 random spikes (the `main` runs' rule) or with every spike, and
compared with the `main` run's `bank0.npz`. `reseed_rebuild.py` rebuilt
the re-seeds of TTM-003-48H and TTM-003-48H-2 the same way from their
re-seed sorts. `run.sh` holds the commands as run. The `main` runs are
those of 2026-12-10.

## Results

`results/seed_clusters.txt`: MountainSort5's clusters of TTM-003-48H's
seed window with the bad periods cut out are spike for spike those of
`main` on the 14 tetrodes without bad periods there. The re-sort started
on 2026-12-16 (`sortings_carry/resort`, at f92c627) made the same
clusters as the cut run on all 16 tetrodes.

`results/banks.txt`, `results/rebuild.txt`:

- The 500-spike rebuilds equal the banks `ttm-sort` wrote, bit for bit:
  `main`'s `bank0.npz` from `main`'s seed sort, and the cut run's from
  the cut seed sort.
- With 500 random spikes, cutting the bad periods out changes the seed
  templates of every tetrode but TT1 and TT2, which come before TT3, and
  TT13 and TT14, whose clusters have 220 to 494 spikes and so take every
  spike for the template. The bank has 56 units against 58: one of
  TT4's five units and TT16's only unit are gone, and one TT3 unit in
  each bank has no match at shift-cosine 0.9. In TTM-003-SD1, cutting
  3 s out of TT13 and TT14 leaves MountainSort5's clusters on the other
  14 tetrodes unchanged (`results/added.txt`) but also changes the
  templates of TT15 and TT16; every unit is kept.
- With every spike, the same cut changes the templates of TT3 and TT15
  only; the other 14 tetrodes' are bit-identical.
- On `main`'s seed sort, every spike gives the same 58 units as `main`
  in TTM-003-48H (template shift-cosine 0.991 to 1.000, median 0.9987).
  On the cut seed sort, every spike gives 58 units, 57 of them matching
  `main`'s (0.957 to 1.000); TT3 has one unit in each bank without a
  match. This bank is, bit for bit, the one the re-sort wrote
  (`results/added.txt`).
- TTM-003-48H-2 (no bad periods in its seed window), on `main`'s seed
  sort: 59 units against 60, all 59 matched (0.987 to 1.000).
- TTM-003-SD1, on the cut seed sort with every spike: the same 55 units
  as `main` (0.992 to 1.000).
- `results/timing.txt`: building a seed bank from its MountainSort5
  sort (`ttm.carry.seed_bank` alone), each rule once per session, one
  after the other, took 13 to 15 s and 1.0 GB peak memory with 500
  spikes and 38 to 56 s and 1.7 to 2.0 GB with every spike. The
  machine was running a sort and another lab pipeline at the same
  time; the rebuilds in `rebuild.txt`, made the same way, took 14 to
  278 s.

`results/tt10_merge.txt`: TTM-003-48H-2's missing unit is a merge. Two
of TT10's eight clusters (MountainSort5 ids 46 and 47) have template
shift-cosine 0.94986 with the draw `main` was made with, so they stayed
apart; 0.95779 with a draw of 500 over TT10's clusters alone; and
0.95551 with every spike, so they merge.

`results/reseeds.txt`: the seven re-seeds of TTM-003-48H and of
TTM-003-48H-2 rebuilt from their re-seed sorts, against the bank as it
stood before each, with the bad periods read as the runs read them. With
500 random spikes the rebuild adds the units each run added, with the
same templates, in all 14 re-seeds. With every spike, units admitted
both ways match at shift-cosine 0.994 to 1.000, and the re-seeds add 41
units to TTM-003-48H against 44, and 38 to TTM-003-48H-2 against 39.
Each re-seed took 21 to 28 s with 500 spikes and 27 to 38 s with every
spike, under the same load as above.

`results/reseed_diff.txt`: four clusters are admitted only with 500
spikes (TTM-003-48H's window 36 on TT15, 48 on TT15 and 72 on TT1;
TTM-003-48H-2's window 72 on TT2). Their best shift-cosine to a
template of their tetrode is 0.783 to 0.795 with the draw and 0.802 to
0.895 with every spike, against the bar of 0.8. Of the 14 clusters
listed there with more than 500 spikes, the cosine with every spike is
the higher for 11, the same to three decimals for 2 and lower for 1.
Noise in a 500-spike mean lowering its cosine would give that
direction; this was not tested further. In
`main` the four became units 2023 and 2025 (TT15, flagged periodic,
1.31 and 0.76 million spikes), 2035 (TT1, 8,416 spikes at 0.05 Hz,
ISI-violation ratio 0.81) and, in TTM-003-48H-2, 2034 (TT2, flagged
periodic). TTM-003-48H's window 48 also admits
a TT13 cluster both ways, but with different templates (snr 5.59 with
the draw, 6.41 with every spike), so `reseeds.txt` counts it once on
each side. `results/bad_share.txt`: 3.9 % of that cluster's spikes are
inside TT13's bad periods, which cover 9 s of the window; the run
sorted that window with its bad periods in. The re-sort cuts them out
of re-seed sorts, so its window 48 clusters may differ
(`investigations/reseed-bad-periods/`).

## Outcome

`template_max_spikes` in `ttm.carry.CarryParams` (f92c627): the seed and
re-seed templates, and the channel their snr is read on, come from
every spike of the window. Runs whose `carry_params.json` has no
`template_max_spikes` read it as 500, so they resume as made.

## The re-sorts

Each `main` run is sorted again with the pipeline as it now is
(`sortings_carry/resort`, `ttm-sort` at f92c627: bad periods cut out of
the seed and re-seed sorts, their templates from every spike) and
compared with `main` over the whole session by
`../periodic-signals/compare_cleaned.py`, in which a spike is in a unit
of the other run when one of that unit's spikes is within 5 samples of
it, at the lag that best aligns the two units, and "in none of its
units" counts the multi-unit unit as one of them. `replicate_summary.py`
sets each comparison beside that of `dither_full`, a whole-session sort
of TTM-003-48H's `main` binary with 1 count of dither, which gives how
far two sorts of one binary differ (`../periodic-signals/README.md`).
A re-sort's re-seeds start from its own bank, so their counts need not
be those of `results/reseeds.txt`, which rebuilt each re-seed on
`main`'s bank. After its comparison a re-sort is renamed `main` and the
run it was compared with `main_pre_2026-12-16` (the subject's
`README.md` in `subjects/`); `main` below is the run it was compared
with.

TTM-003-48H (`results/resort_vs_main_48h_*.csv`,
`results/resort_48h_summary.csv`): 58 seed units and 44 from re-seeds,
as in `main`. Over TT4 to TT12, leaving out units flagged periodic, the
re-sort has 0.17 % more unit spikes than `main`, 3.3 % of `main`'s unit
spikes are in none of its units and 3.5 % of its unit spikes are in none
of `main`'s; for `dither_full` these are -0.7 %, 7.3 % and 6.8 %. One of
`main`'s 45 units there keeps under 0.8 of its spikes in the re-sort's
units (TT4's re-seeded unit 2036, 930 spikes), against 6 for
`dither_full`. The re-sort has one unit more there, on TT7: unit 2027,
added by the re-seed after window 48, whose sort now leaves out that
window's bad periods. It has 317,027 spikes from 24.5 h on; 59 % of
them are in `main`'s unit 25 and 24 % in none of `main`'s units. Its
template has shift-cosine 0.950 to unit 25's and 0.928 to unit 24's,
its ISI-violation ratio is 0.020 against 0.008 to 0.012 for the other
TT7 units, and its cross-correlograms with units 24 and 25 have the
shape of `main`'s pair 24 and 25: a notch within 0.25 ms of zero lag and
no trough beyond it (`results/resort_48h_tt7.txt`). Whether it is a
cell of its own is open. On TT3, where no spikes were seen during the
recording, seed unit 7 changed with the cut: 16,739 spikes against
2,613, ISI-violation ratio 1.2.

TTM-003-48H-2 (`results/resort_vs_main_48h2_*.csv`,
`results/resort_48h2_summary.csv`, `results/resort_48h2_tt4.txt`): 59
seed units against 60, by TT10's merge above, and 40 from re-seeds
against 39. MountainSort5's re-seed clusters are those of `main` on
every tetrode in every re-seed window but TT16 in window 60, which has
6 s of bad periods, so the other differences between the re-seeds come
from the banks they start from. No whole-session replicate of this
session was sorted. Over TT4 to TT12, leaving out units flagged
periodic, the re-sort has 0.44 % fewer unit spikes than `main`, 4.7 % of
`main`'s unit spikes are in none of its units and 4.3 % of its unit
spikes are in none of `main`'s. Two of `main`'s 41 units there keep
under 0.8 of their spikes in the re-sort's units, TT4's re-seeded unit
2037 (0.72, 2,591 spikes) and TT6's unit 23 (0.79), and three of the
re-sort's 41 keep under 0.8 in `main`'s, all on TT4: 2003 (0.77), 2031
(0.74) and 2038 (0.77). TT10's seed units 35 and 36, which the merge
above joins, have 79 and 70 % of their spikes in the re-sort's unit 35
alone and 91 and 86 % in its units. TT4 has one unit more in the
re-sort (below). On TT1 and TT2, where 9 and 8 of `main`'s 10 units
keep under 0.8 of their spikes in the re-sort's, both runs add the
same number of units, at different re-seeds: the re-sort adds a TT1
and a TT2 unit after window 36, where `main` adds none, and one TT2
unit after window 48, where `main` adds one TT1 and two TT2 units. Both
add a TT2 unit after window 72, `main`'s 2034 (best shift-cosine 0.788
to its tetrode's templates) and the re-sort's 2035 (0.693).

TT4's extra unit comes from the carry's retirement
(`docs/sorting_pipeline.md`, step 5): a unit that accepted under 100
spikes in each of the last 2 windows it was matched in is left out of
the matching, with its template unchanged, until a window whose index is
a multiple of 6, where every unit is matched. TT4's unit 2003, added by
the re-seed after window 12, has 39,232 spikes in `main` in windows 13
to 17 and under 150 in each 3 h from window 24 to 59; both runs retire
it from window 26. In window 36, `main`'s 2003 accepted 99 spikes and
the re-sort's 113, 90 of them within 5 samples of `main`'s 2003's;
their templates had shift-cosine 0.999 before that window. So the
re-sort's 2003 stayed in the matching, while `main`'s was matched only
in windows 42, 48 and 54 (86, 82 and 92 spikes) until window 60. In
windows 37 and 38 the re-sort's 2003 accepted 109 and 185 spikes, 92
and 155 of them within 5 samples of no spike `main` accepted for its
TT4 units. Its template, blended toward the spikes it accepts, has
shift-cosine 0.38 to `main`'s 2003's by window 61 and over 0.95 again
from window 83. Of the re-sort's 2003's spikes in each 3 h
from window 42 to 77, 35 to 43 % are in `main`'s unit 2013, 13 to 29 %
in unit 15 and 27 to 47 % in none of `main`'s six TT4 units (its TT4
multi-unit unit not counted). Both runs' re-seeds after window 60 have
the same TT4 clusters. The re-sort's template of one of them has
shift-cosine 0.969 to `main`'s 2003's template, over the bar of 0.8,
and at most 0.391 to the re-sort's TT4 templates, so only the re-sort
adds it, as 2031: 92,052 spikes, ISI-violation ratio 0.22. From
window 60 to 77, 53 to 65 % of 2031's spikes are in `main`'s 2003, and
from window 78 on, 26 to 41 % of 2031's and 31 to 55 % of the
re-sort's 2003's. TT4's last re-seeded unit has the same template in
both runs (shift-cosine 0.994) and 2,591 spikes in `main` (2037)
against 150 in the re-sort (2038), whose template has shift-cosine
0.795 to 2031's; 49 % of `main`'s 2037's spikes are in the re-sort's
2031. Whether other retired units, once matched again, drift onto
other spikes as 2003 did here was not checked, in this run or others.

TTM-002-48H (`results/resort_vs_main_ttm002_48h_*.csv`,
`results/resort_ttm002_48h_summary.csv`,
`results/resort_ttm002_48h.txt`): the seed window and the re-seed
windows up to 72 have no bad periods, and MountainSort5's clusters in
them are those of `main` on every tetrode. Both runs keep 68 seed units.
`main` added 72 units at re-seeds and the re-sort 27. The re-seed after
window 84, with 87 to 342 s of bad periods on seven tetrodes, added 47
in `main`, 34 of which accept no spike, and 6 in the re-sort, as many as
`docs/sorting_pipeline.md` (step 4) reports for this re-seed rebuilt
with the bad periods cut out. `main` also re-seeded after its last
window, as the pipeline did until 2026-12-15 (step 6), adding 5 units
that accept no spike. So `main` has 101 units with spikes and the
re-sort 95. Over all 16 tetrodes (the summary's row "all"), leaving out
units flagged periodic, the re-sort has 0.24 % more unit spikes than
`main`, 4.2 % of `main`'s unit spikes are in none of its units and 4.5 %
of its unit spikes are in none of `main`'s. No replicate of this session
was sorted; for `dither_full`, on TTM-003-48H, these are -0.7 %, 7.9 %
and 7.5 % over its 16 tetrodes. Nine of `main`'s 101 units keep under
0.8 of their spikes in the re-sort's units, seven of them added after
window 84, and six of the re-sort's 95 in `main`'s. The 13 units `main`
added after window 84 that accept spikes hold 344,643 spikes, 0.2 % of
its unit spikes.

The re-seeds after windows 48 and 72 find the same clusters in both
runs; which of them join the bank differs through the clusters'
templates (500 random spikes in `main`, every spike in the re-sort) and
the banks they are compared with. After window 48 `main`'s template of a
TT5 cluster has best shift-cosine 0.797 to `main`'s unit 25, so `main`
adds it, as 2005 (668,225 spikes, 34 % of them in the re-sort's unit 25
and 30 % in none of the re-sort's units), and 0.800 to the re-sort's
unit 25; the re-sort does not add it. The re-sort adds a TT4 cluster, as
2004, whose template has shift-cosine 0.788 to the re-sort's unit 23 and
0.814 to `main`'s; `main` does not add it. (`main`'s 2004 is another TT4
cluster, which is the re-sort's 2005, shift-cosine 0.999.) After window
72 the re-sort adds a TT15 unit, 2020 (292,688 spikes, flagged
periodic), whose template has shift-cosine 0.711 to the re-sort's unit
2012 and 0.791 to `main`'s; `main` adds none there. 44 % of the spikes
of `main`'s unit 2012 are in the re-sort's 2020, and unit 2012's snr in
the run's analyzer (step 8) is 2.98 in `main` against 4.59 in the
re-sort. Of the other tetrodes, TT16 changes most (12.7 % of `main`'s
unit spikes in none of the re-sort's units; `main`'s TT16 units have
analyzer snr 3.8 to 6.1), then TT2 (7.9 %) and TT14 (7.0 %), with the
spikes they change spread over their units.

TTM-001-48H (`results/resort_vs_main_ttm001_48h_*.csv`,
`results/resort_ttm001_48h_summary.csv`,
`results/resort_ttm001_48h.txt`): `main` was sorted at def4050, and the
library changed between then and f92c627 only by the three fixes the
re-sorts were made for: the bad periods cut out, the templates from
every spike, and no re-seed after the last window. No tetrode has bad
periods in the seed window or in a re-seed window, and MountainSort5's
clusters in each are those of `main` on every tetrode. `main`'s binary
was deleted on 2026-12-15 and the re-sort built it again. The re-sort's
whitening file and its table of periodic subtraction are byte-identical
to `main`'s, and `main`'s seed bank, rebuilt on the re-sort's binary
from `main`'s seed sort with 500 random spikes, has templates
bit-identical to `main`'s. As far as the rebuilt binary can be checked,
the two runs differ by the template rule (500 random spikes or every
spike), and by `main`'s re-seed after its last window, whose 5 units
accept no spike. `main` has 104 units with spikes and the re-sort 105,
and neither has a unit flagged periodic. Over all 16 tetrodes, leaving
out units flagged periodic (none here), the re-sort has 0.02 % fewer
unit spikes than `main`, 3.5 % of `main`'s unit spikes are in none of
its units and 3.5 % of its unit spikes are in none of `main`'s. No
replicate of this session was sorted; for `dither_full`, over
TTM-003-48H's 16 tetrodes, these are -0.7 %, 7.9 % and 7.5 %. Three of
`main`'s units keep under 0.8 of their spikes in the re-sort's units and
three of the re-sort's in `main`'s, all six added at re-seeds.

The seed keeps 76 units in `main` and 73 in the re-sort. Three pairs of
seed clusters just under the merge bar of 0.95 with 500 random spikes
reach it with every spike: on TT4 (shift-cosine 0.9499 with 500 random
spikes, 0.9519 with every spike), TT5 (0.9499, 0.9531) and TT11 (0.9478,
0.9521). Each time a later re-seed of the re-sort adds a unit whose
spikes are mostly those of one of the two units `main` keeps apart: on
TT4 after window 12 (unit 2000, 89 % of its spikes in `main`'s unit 15),
on TT11 after window 36 (2011, 92 % in `main`'s 50) and on TT5 after
window 72 (2025, 93 % in `main`'s 21). Until then the re-sort has no
unit of its own for these spikes. In each 6 h block before the re-seed,
53 to 62 % of the spikes of `main`'s TT4 unit 15 and TT11 unit 50 are in
the re-sort's unit holding the merged pair (14 and 46) and 18 to 38 % in
none of the re-sort's units of the tetrode (its multi-unit unit not
counted). The spikes of `main`'s TT5 unit 21 are mostly in the re-sort's
unit 19 in windows 0 to 11 (63 %) and in its unit 16 in windows 48 to 71
(76 to 79 %). From windows 24, 48 and 84 on (TT4, TT11 and TT5), 79 to
98 % of the spikes of each of these three `main` units per 6 h block are
in the unit the re-sort added. In the seed window the merged pairs have
shift-cosine 0.95 or more; the clusters the re-seeds add have best
shift-cosine 0.698 (TT4), 0.772 (TT11) and 0.784 (TT5) to their
tetrode's carried templates (each unit's template as the carry has
blended it toward its accepted spikes, window by window). Which of the
two, the merge or the split, is right for these cells was not checked.

Of the units added at re-seeds, 23 in each run form pairs with a unit of
the other run added at the same re-seed on the same tetrode, each unit
of a pair being the other's best match in the other run. 21 of these
pairs share 80 to 98 % of each one's spikes. TT4's pair after window 48
(`main`'s 2011, the re-sort's 2014) shares 42 and 39 %, and TT1's pair
after window 24 (2002 in both) comes from different clusters (below).
`reseed_diff.py`, run on each run's bank (on the re-sort's binary for
`main`), gives the best shift-cosines behind the admissions that differ.
On one bank or both, four of them change with the template rule, each
within 0.01 of the re-seed bar of 0.8: a TT1 and a TT12 cluster after
window 24 that `main` adds as 2002 and 2006 (0.798 and 0.795 with 500
random spikes, 0.806 and 0.805 with every spike, on `main`'s bank, and
within 0.003 of these on the re-sort's), a TT10 cluster after window 36
that the re-sort adds as 2010 (0.802 and 0.799 on `main`'s bank) and a
TT1 cluster after window 48 that the re-sort adds as 2013 (0.810 and
0.799 on its own bank). The others follow from banks that already
differ: on each bank, either rule puts them on the same side of the bar
(the values below are with every spike). The TT12 cluster the re-sort
adds after window 36, as 2012, has 0.787 to its bank and 0.810 to
`main`'s, through `main`'s 2006. The TT12 cluster `main` adds after
window 48, as 2013 (0.661), has 0.909 to the re-sort's bank, through the
re-sort's 2012; after window 72 the re-sort adds a TT12 cluster, as
2027, whose template has shift-cosine 0.953 to `main`'s unit 2013's
template. After window 84 the re-sort adds a TT15 cluster of 318 spikes,
as 2031 (0.793 to its bank, 0.815 to `main`'s), and `main` a TT16
cluster, as 2027 (0.793 to its bank, 0.840 to the re-sort's). Both runs
add two TT4 units after window 24 and one after window 48; `main`'s 2004
and 2011 and the re-sort's 2004 and 2014 keep under 0.6 of their spikes
in any one unit of the other run, and three of the four have analyzer
snr under 4.

On TT1 both runs add cluster 1 of the re-seed after window 24 (`main`'s
2001, the re-sort's 2002), and `main` also adds cluster 8, the window 24
TT1 cluster whose admission changes with the rule (above), as 2002. In
windows 25 to 35, 57 to 61 % of the re-sort's 2002's spikes per 3 h
block are in `main`'s 2001 and 36 to 37 % in `main`'s 2002; from window
36 on, 79 to 98 % are in `main`'s 2002. In `main`, unit 2001's carried
template moves toward that of seed unit 0: it is unit 0's nearest
template from window 55, at shift-cosine 0.891, rising to 0.948 in
window 60. From window 60 on, 76 to 99 % of the spikes of the re-sort's
unit 0 per 3 h block are in `main`'s 2001. From window 57 to 95,
`main`'s unit 0 accepts 4,102 to 21,143 spikes per window against 16,449
to 36,510 for the re-sort's, while `main`'s unit 0's template moves away
from that of the re-sort's unit 0 (shift-cosine 0.75 by window 93).

TTM-003-SD1 (`results/resort_vs_main_sd1_*.csv`,
`results/resort_sd1_summary.csv`, `results/resort_sd1.txt`): the session
has 11 windows, so neither run re-seeds (the first re-seed follows
window 12). `main` was sorted at 68103d6, before 77d7358 and 66adba1
changed how the binary stage subtracts periodic signals, so the re-sort
built the binary again. The two binaries differ in 2 of their 302 blocks
of 60 s, at 8,700 s and 12,720 s (windows 4 and 7), where the re-sort
subtracted 2 more of the 1,204 bursts of the 20 Hz periodic signal
(`bursts20`) found in each of those blocks; their whitening files are
byte-identical. The re-sort's seed clusters are those of `main` on the
14 tetrodes without bad periods in the seed window, and those of the cut
seed sort above on all 16. Its bank's templates are bit-identical to
those of the every-spike bank rebuilt from that sort: 55 units, matched
to `main`'s at shift-cosine 0.992 to 1.000. Both runs have 55 units,
each of which has the unit with its own id in the other run as its best
match, and the same six are flagged periodic (two each on TT1, TT2 and
TT15). Over TT4 to TT12 the re-sort has 0.02 % more unit spikes than
`main`, 2.2 % of `main`'s unit spikes are in none of its units and 2.2 %
of its unit spikes are in none of `main`'s, and every unit there keeps
0.90 or more of its spikes in the other run's units. No replicate of
this session was sorted; for `dither_full`, over TTM-003-48H's TT4 to
TT12, these are -0.7 %, 7.3 % and 6.8 %. Over all 16 tetrodes, two units
in each run keep under 0.8 of their spikes in the other's units: TT2's
unit 7, flagged periodic (0.775 in `main`, 0.798 in the re-sort), and
TT14's unit 45 (0.766 and 0.794; 2,274 and 2,213 spikes, ISI-violation
ratio 5.8 and 1.2). TT13 and TT14, the two tetrodes whose seed clusters
the cut changed, change the most: 6.4 and 13.3 % of `main`'s unit spikes
there are in none of the re-sort's units, and 12.6 and 13.3 % the other
way. Whether the cut is the cause was not checked. The re-sort's log
names f92c627; the library then also held 1b1f482, which adds a carry
option the run did not use.

## Files

- `rebuild_seed.py`: a seed bank rebuilt from a seed sort on disk.
- `sd1_seed.py`: TTM-003-SD1's cut seed sort and its bank.
- `window0_bad.py`: seconds of bad periods per tetrode in the seed
  window.
- `seed_clusters.py`: two seed or re-seed sorts' clusters compared per
  tetrode.
- `same_tetrodes.py`: tetrodes whose templates are bit-identical in two
  banks.
- `compare_banks.py`: units of two banks matched per tetrode by
  shift-cosine.
- `tt10_merge.py`: the merge cosines of TTM-003-48H-2's TT10 clusters.
- `reseed_rebuild.py`: a run's re-seeds rebuilt with each template
  rule.
- `reseed_diff.py`: per cluster, the snr and best cosine behind each
  rule's admission.
- `unit_fate.py`: quality metrics and flags of units in a run's
  analyzer.
- `bad_share.py`: share of a re-seed cluster's spikes inside bad
  periods.
- `pair_check.py`: template cosines and cross-correlograms of units
  on one tetrode.
- `window_bad.py`: seconds of bad periods per tetrode in given windows.
- `bank_compare.py`: one tetrode's templates in two runs' banks after a
  re-seed.
- `unit_track.py`: a unit's accepted spikes and carried template in two
  runs, window by window.
- `unit_windows.py`: units of two runs in blocks of windows, and the
  share of one run's spikes in the other's units.
- `window_overlap.py`: one window's accepted spikes of a unit in one
  run against those of units in another.
- `merge_pairs.py`: the seed's merge cosines on given tetrodes, with
  500 random spikes and with every spike.
- `binary_diff.py`: two binaries of one session compared in 60 s
  blocks.
- `run.sh`: the commands as run.
