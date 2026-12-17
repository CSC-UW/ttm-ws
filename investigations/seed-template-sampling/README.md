---
title: Random spikes in the seed templates
updated: 2026-12-17
---

# Random spikes in the seed templates

## Setting

`ttm-sort`'s seed (`docs/sorting_pipeline.md`, step 4) sorts the first
1800 s window with MountainSort5, takes each cluster's template and
snr, keeps clusters with snr 4.5 or more and 100 spikes or more, and
merges clusters of a tetrode whose templates have shift-cosine 0.95 or
more (the cosine at the best shift up to 10 samples). Each re-seed
(step 6) takes templates and snr the same way. Until f92c627 a template
was the mean of up to 500 spikes of its cluster drawn at random
(`ttm.carry.unit_templates`), and the snr was read on the channel where
the negative peak of the mean of up to 100 random spikes was largest
(`ttm.sorting.group_main_channel_indices`). SpikeInterface draws each
of the two samples from its own generator, seeded once, which takes
every cluster's sample in turn in the order of the sorting, tetrode by
tetrode. A cluster with no more spikes than the sample size takes them
all.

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
`../periodic-signals/compare_cleaned.py`. `replicate_summary.py` sets
each comparison beside that of `dither_full`, a whole-session sort of
TTM-003-48H's `main` binary with 1 count of dither, which gives how far
two sorts of one binary differ (`../periodic-signals/README.md`).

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

## Files

- `rebuild_seed.py`: a seed bank rebuilt from a seed sort on disk.
- `sd1_seed.py`: TTM-003-SD1's cut seed sort and its bank.
- `window0_bad.py`: seconds of bad periods per tetrode in the seed
  window.
- `seed_clusters.py`: two seed sorts' clusters compared per tetrode.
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
- `run.sh`: the commands as run.
