---
title: Spike sorting pipeline for 48 h tetrode recordings
updated: 2026-12-25
status: needs_verification
---

# Spike sorting pipeline

What is done to a 48 h tetrode recording to get spike trains, in order,
with the parameters used. Each step has a collapsed "Why" note with the
measurements behind it, and each note ends with links to the studies that
made them, for readers who want the alternatives tested and the details.

## Setup and terms

The recordings are from mice with 16 tetrodes (64 channels) sampled at
30 kHz for about 48 h. Some recordings include optogenetic stimulation:
in TTM-003-48H, 207 ms light pulses at 1 Hz, in trains of 58 to 60
pulses, every 2 h. A light-driven cell is a unit whose firing rises
during the pulses: a transient responder answers only the onset, and a
sustained responder keeps firing through the pulse.

- Tetrodes are TT1 to TT16. Channels keep their acquisition names (CH1
  to CH64; TT1 is CH34, CH36, CH38, CH40). A sorting's `group` property
  is the tetrode index from 0 (group 0 is TT1).
- Sortings: each recording's `sortings_carry/main` has been its run
  with the guard (step 5) and the circus-omp fix (step 5.2) since
  2026-11-09. From 2026-12-07 for TTM-003-48H and TTM-003-SD1, and
  from 2026-12-08 for TTM-003-48H-2, it was the run that also had the
  seed at 4.5, check before picking and retirement (steps 4 to 6), the
  run before being `main_t55s50`. From 2026-12-10 it was the run that
  also subtracts the periodic signals (step 2), the run before being
  `main_nosub`. Since 2026-12-17 for TTM-003-48H, 2026-12-18 for
  TTM-003-48H-2 and 2026-12-21 for TTM-003-SD1 it is a new sort with bad
  periods cut out of the seed and re-seed sorts, each unit's template
  taken from all its spikes in the window and no re-seed after the last
  window (steps 4 and 6), the run before being `main_pre_2026-12-16`.
  The new sorts of TTM-003-48H and TTM-003-48H-2 use the previous run's
  binary. TTM-003-SD1's built its binary again, because the binary stage
  changed after the previous run was made (step 2). TTM-002-48H's and
  TTM-001-48H's `main`, first sorted on 2026-12-11 and 2026-12-14, were
  replaced the same way on 2026-12-18 and 2026-12-21. Their binaries,
  deleted on 2026-12-15, were built again by an unchanged binary stage.
  Counts
  below from TTM-003-48H's and TTM-003-48H-2's sortings were made on
  earlier runs, mostly the first (named `main_noguard`; TTM-003-48H's
  was deleted on 2026-12-09), unless the passage says otherwise; the
  linked studies name the run.
- Manifest: the per-recording TOML file in `subjects/<id>/experiments/`
  that names the session and lists its bad channels and tetrodes, the
  light schedule, and the experimenter's observations.
- Window: the recording is cut into consecutive 1800 s windows from its
  first sample, numbered from 0 (96 windows for 48 h).
- MAD noise: the median absolute deviation divided by 0.6745, a robust
  estimate of a trace's standard deviation.
- Template: a unit's mean waveform, 90 samples (30 before the spike time,
  60 after) on each wire of its tetrode. The bank is the set of templates
  carried from window to window, one per unit.
- Matched-filter snr: a spike's projection on its unit's template scaled
  to unit length, both whitened (step 3), divided by the MAD noise of
  that projection over six 10 s blocks of the window (step 5.1). Template
  snr is SpikeInterface's quality metric: the template's peak on its
  largest wire over that wire's noise, both from the sorted window (the
  plain window in step 4, the whitened one in step 6). The noise is the
  mean MAD of the window's 0.5 s chunks, laid end to end from its start,
  that are clear of the tetrode's bad intervals, as the analyzer stage
  measures noise levels (step 8).
- Neighbour-subtracted snippet: the 90 samples around a spike after
  subtracting every other fitted spike, so overlapping spikes do not
  distort it. Cosines between a snippet and a template are taken over all
  samples and wires together.
- Lead spike: a spike with no spike of the same unit in the 10 ms
  before it, so it is not the smaller second spike of a burst.
- Hybrid ground truth: a copy of the first 12 windows (6 h) of
  TTM-003-48H's preprocessed data with 21 known units added: real
  templates moved to other tetrodes, with troughs of 5 to 14 MAD noise on
  their largest wire, bursts, and slow changes of size and shape. Three
  of them answer the real light pulses with one full-size spike followed
  by a train of half-size spikes, as a sustained responder recorded in
  TTM-003 does. Small units have troughs of 6 MAD noise or less (11 of
  the 21), large units the rest. A unit's spike counts as found when it
  lies within 10 samples (0.33 ms) of a ground-truth spike; recall,
  precision and F1 (their harmonic mean) follow. With every choice
  below, the pipeline finds small units at recall 0.73 and precision
  0.91 (F1 0.81) and large units at 0.93 and 0.91 (F1 0.92). Comparisons
  in the "Why" notes say which other choices were in place when they
  were run.
- The earlier pipeline: the lab's previous sort of these recordings
  (2026-06), which matched templates on all 64 channels at once, admitted
  fits of at least 0.8 of the template's size, used the plain median
  reference and no whitening, and replaced each template every window
  by the mean of its accepted spikes.
- `<session>` is the session's directory on the data volume.

Run times are for TTM-003-48H on one server (Intel Xeon Platinum 8276M,
224 threads, 1.5 TB RAM; the GPU is not used).

## Steps

| # | Step | Command | Output |
|---|---|---|---|
| 0 | [Before sorting](#0-before-sorting) | `ttm-convert`, `ttm-experiment-params` | Zarr store, `experiment_params.json` |
| 1 | [Bad periods](#1-bad-periods) | `ttm-bad-periods` | table of bad intervals per tetrode |
| 2 | [Filter and reference](#2-filter-and-reference) | `ttm-sort binary` | preprocessed binary, int16 (about 660 GB) |
| 3 | [Whitening](#3-whitening) | `ttm-sort seed` | one matrix per tetrode |
| 4 | [Seed templates](#4-seed-templates) | `ttm-sort seed` | the starting bank |
| 5 | [Carry-forward matching](#5-carry-forward-matching) | `ttm-sort carry` | accepted spikes and updated bank per window |
| 6 | [Re-seeding](#6-re-seeding) | `ttm-sort carry` | units added to the bank |
| 7 | [Export](#7-export) | `ttm-sort export` | SpikeInterface sorting |
| 8 | [Analyzer and metrics](#8-analyzer-and-metrics) | `ttm-sort analyzer` | SortingAnalyzer with multi-unit units and quality metrics |
| 9 | [Curation](#9-curation) | | not yet defined |

To run it on a recording that has been through step 0 (each command
resumes where it stopped):

```bash
ttm-bad-periods --subject TTM-003 --experiment TTM-003-48H
python subjects/ttm-003/scripts/laser_pulses.py --subject TTM-003 --experiment TTM-003-48H
ttm-sort all --subject TTM-003 --experiment TTM-003-48H \
  --pulses subjects/ttm-003/results/laser_pulses_2026-10-20_09-02-12.csv
```

- The pulse table is a CSV with one row per delivered pulse, `onset_s`
  and `offset_s` in seconds from the recording's first sample; the
  TTM-003 script writes it to `results/laser_pulses_<session name>.csv`.
  Each subject with stimulation needs a script that makes it from its
  TTL events. With it, spikes from each onset to 100 ms after the offset
  stay out of the relative floor's reference (5.3.4) and the template
  updates (5.5), and step 5.4 runs. `--no-pulse-relax` keeps the
  exclusion and skips step 5.4, for pulses under which no cell's spikes
  shrink, such as TTM-003-48H-2's 64 ms pulses at 0.3 mW.
  `--pulse-exclude-post-ms`, `--pulse-relax-post-ms` and
  `--sustained-start-ms` set the spans for other pulses. Without
  `--pulses`, every spike counts as outside pulses, and a recording
  stimulated like TTM-003-48H loses most of its sustained responders'
  smaller in-pulse spikes.
- `ttm-sort readmit` replays steps 5.3 and 5.4 on a finished carry's
  saved fits with other pulse-rule settings (`--no-pulse-relax`,
  `--pulse-relax-post-ms`), with the carry's own pulse table and bad
  periods, and keeps the carry's decisions in each window's file
  (`reason_carry`). The templates, and so the matching, depend on those
  settings only through the template update's counts (5.5): a relaxed
  fit can bring a unit to the 100 accepted spikes an update needs, or
  stop a spike just after the excluded span from counting as a lead
  spike. On TTM-003-48H that changed one update's pool by one spike in
  29,302 (`investigations/pulse-rule-span/`), so the replay gives what a
  new carry would but for that. Then run `export`, move `analyzer.zarr`,
  `multi_unit/`, `sorting_mua/` and `pc_metrics.csv` aside (the
  `analyzer` stage reuses what it finds), and run `analyzer`.
- `ttm-sort` writes to `<session>/sortings_carry/<run>/` (`--run`,
  default `main`). Its stages (`binary`, `seed`, `carry`, `export`,
  `analyzer`; with `--slow-noise` also `noise-scale`, before `carry`) can be
  run one at a time. `--binary` sorts an existing preprocessed binary
  instead of writing one in step 2.
- End to end on TTM-003-48H: about 19 to 20 h (estimated from the
  steps' measured times): the offset fit 13 min, the binary 40 min, the
  seed sort 30 min, the 96 windows about 14.5 h, and the seven re-seed
  sorts about 3.5 h, run one after another, through `export`. The
  `analyzer` stage, which `ttm-sort all` also runs, took another 1.7 h
  (step 8), so about 21 h in all.

## 0. Before sorting

- `ttm-convert`: the Open Ephys session to a Zarr store (blosc-zstd,
  lossless), raw int16 samples (0.195 uV per bit), unfiltered, channels
  in tetrode order with the tetrode layout attached. Steps 1 and 2 both
  start from it.
- `ttm-experiment-params`: writes `experiment_params.json` from the
  manifest, including the experimenter's observations
  (`docs/pipeline.md`, "Observations"). Read them before curating.

## 1. Bad periods

`ttm-bad-periods`, per tetrode, writes `bad_periods/bad_periods.csv`
(one row per tetrode and interval: tetrode, start and end in seconds,
`kind`, the wires involved):

- Input: the store bandpassed and referenced as in step 2 (aligned
  median, offsets fitted the same way), without the manifest's bad
  channels and tetrodes, computed from the store as it is read. When
  step 2's binary already exists, `--binary
  <session>/sortings_carry/<run>/binary` scans it instead.
- Per second: each wire's rms and the tetrode's median wire-to-wire
  correlation.
- Baselines: a centred 30 min running median of each wire's rms and of
  the tetrode's median correlation, computed three times; after the
  first and second pass, seconds in which any wire of the tetrode
  exceeds twice its baseline (padded 30 s on each side) are left out of
  all of the tetrode's baselines.
- A second is flagged `loud` when any wire's rms exceeds 3 times its
  baseline, `common` when the median correlation exceeds its baseline by
  0.25 and the median wire's rms is twice its baseline, and `global` on
  every tetrode when three quarters of the tetrodes (12 or more of 16)
  are flagged in it.
- Flagged seconds of a tetrode join into one interval when less than
  5 s apart, or when every second between them has a wire at twice its
  baseline; intervals are padded 1 s on each side.
- `bad_periods_params.json` records the input (store or binary,
  reference, channels left out). The scan's sums are cached in
  `bin_stats_0p1s.npz` and reused for the same input, so thresholds can
  be changed without rescanning.
- Cost: from the store, 57 min (the offset fit 13 min, the scan 43 min
  with 48 workers); from step 2's binary, 11 min.

<details>
<summary>Why</summary>

During movement or handling, a tetrode's wires can carry large signals
that are not spikes. Step 5 drops fits inside a tetrode's bad intervals
and leaves those intervals out of the template updates, so templates do
not learn the artefact. The table is per tetrode because groups of
tetrodes fail together for minutes while the others stay clean: on
TTM-003-48H the flagged time per tetrode is 0.01 to 1.3 % of the
recording, and 18 s are flagged on every tetrode.

The scan reads the aligned reference because that is what the sorter
reads. The detector was first run on the plain median of all channels.
On TTM-003-48H the aligned reference cut TT16's flagged time from
12,399 s (7.2 %) to 1,146 s, removed the shared-signal flags of TT13
(97 s) and nearly all of TT1's (55 to 3 s), and changed the other
tetrodes by 6 s or less; TT3's shared-signal flags (about 1,300 s)
remain. Leaving out CH22 (a bad channel of TT15) changes only TT15,
whose shared-signal flags on its three remaining wires rise from 6 to
1,067 s.

Details and checks of the thresholds:
[`docs/developer_notes/bad_periods.md`](developer_notes/bad_periods.md),
[`docs/reports/2026-10-26_ttm003_bad_periods.md`](reports/2026-10-26_ttm003_bad_periods.md),
[`investigations/carry-bakeoff/`](../investigations/carry-bakeoff/README.md)
("Bad periods on the aligned binary").

</details>

## 2. Filter and reference

Written once to a binary of int16 ADC counts:

- The manifest's bad channels, and every channel of its bad tetrodes,
  are removed first: they are neither in the reference nor sorted. A
  tetrode that loses a wire is sorted on the wires it has left; a
  tetrode with none is not sorted. `--keep-bad-channels` keeps them.
- Bandpass 300 to 6000 Hz: Butterworth of order 5 in each direction,
  applied forward and backward (zero phase), float32.
- Aligned median reference. Per window, each wire i has an offset
  tau_i (in samples, fractional) and a gain g_i. The wire is shifted
  earlier by its offset, y_i(t) = x_i(t + tau_i) (by FFT), and its gain
  times the median of all the recording's shifted wires (both banks)
  is subtracted:
  out_i(t) = y_i(t) - g_i median_j y_j(t). The output stays in the
  shifted time, which moves spike times by the offset: median 7
  microseconds, at most 40 (1.2 samples), on TTM-003-48H.
- Offsets and gains are fitted per window on six blocks of 20 s,
  centred at 1/7, 2/7, ..., 6/7 of the window. In each block, only
  samples within 15 samples of a large common event are used: those
  where the median of the wires departs from its own median by more than
  5 MAD noise, either sign. A block counts only if it has 3000 such
  samples. On those samples each wire is fitted by least squares as
  x_i = g m + b m' (m the median, m' its slope), which gives
  tau_i = -b / g; this is repeated three times on the shifted wires, and
  g_i is the least-squares gain on the shifted median.
- Each window's offsets and gains are the per-wire median over the
  counting blocks of that window and the two windows on each side (up to
  30 blocks; fewer at the ends of the recording), and need at least 3. A
  window without 3 takes the estimate of the nearest window that has
  them; if no window has them, the plain median is used (shift 0, gain
  1). Every window of TTM-003-48H had its own estimate.
- The manifest's periodic signals that can be subtracted are taken out
  of the referenced traces in 60 s blocks, each read with 0.1 s on
  either side (`ttm.periodic_subtraction`). For one on the sample clock,
  each channel's mean cycle over the block, counting cycles from frame
  0, is subtracted at every cycle. For a free-running one with
  `carrierHz` and `windowMs`, bursts are found where the power in
  `carrierHz` of the store (without the removed channels), summed over
  channels and smoothed over 1 ms, peaks above its median plus 10 MAD,
  at least 30 ms apart, and a peak is kept if its interval to a
  neighbouring peak is within 2 ms of the signal's period. Each burst's
  snippet (`windowMs` around its peak) is aligned to the block's mean
  burst by the shift of up to 10 samples at which its power smoothed
  over 0.2 ms best matches the mean power, twice, and the mean burst is
  subtracted there. Cycles and bursts that overlap a tetrode's bad
  periods are left out of that tetrode's means, and channels inside
  their bad periods out of the detection power and its threshold. For
  TTM-003 these are the 300-sample cycle and the bursts at 7 to 8.6 kHz
  (step 8). `periodic_subtraction.json` holds the parameters,
  `periodic_subtraction.csv` each block's counts, and
  `--no-subtract-periodic` leaves the signals in.
- The result is clipped to the int16 range and rounded to the nearest
  ADC count (0.195 uV). The largest value on TTM-003-48H is about
  29,000 counts, inside the range of plus or minus 32,767.
  `--binary-dtype float32` keeps float32 instead.
- Cost: the offset and gain fit 13 min (16 threads); the binary about 40
  min (64 jobs). On one 60 s block of TTM-003-48H, in four runs with the
  machine's load average at 117 to 150, the block's preprocessing read
  at once took 25 to 57 s (26 to 40 s in 1 s chunks), reading the store
  2.5 to 3.3 s and the subtraction 5.5 to 8.6 s, with 5.2 GB per job.

<details>
<summary>Why</summary>

Reference and ground are tied to one skull screw over the cerebellum, so
whatever the screw picks up appears on every wire, in large common events
(tens to hundreds of uV). The headstage samples its channels one after
another, about 1 microsecond apart within each bank of 32, and each
electrode adds its own small delay, so on each wire the common event
arrives at its own offset from the median. Subtracting the plain median
then leaves 7 to 30 uV of each common event on the wires, where the
spike-band noise is 4 to 5 uV, and on tetrodes with few or no real cells
the matcher fitted units to these remainders. Shifting and scaling each
wire before subtracting removes 70 to 90 % of the remainder.

Measured against the plain median, with the matching of step 5:

- On the hybrid ground truth, small-unit precision rose from 0.866 to
  0.909 and small-unit F1 from 0.786 to 0.811; large units were
  unchanged (F1 0.911 and 0.917).
- Over the 48 h, on four tetrodes where the experimenter saw no spikes
  during the recording (TT3, TT13, TT14 and TT16), the spikes assigned
  fell from 7.8 M to 0.7 M.
  The light-driven cells' responses were unchanged: for example, the
  TT4 sustained responder's rate in the first 10 ms after pulse onset ranged over
  the 24 two-hour blocks from 187 to 425 Hz with the plain median and
  from 202 to 429 Hz with the aligned one.

Pooling blocks over neighbouring windows keeps a single block inside an
artefact from setting a window's offsets. The estimator was tested on
TTM-003-48H and two other 48 h recordings (TTM-001-48H, TTM-002-48H),
estimating from some blocks of each window and measuring on the others.
Without pooling, a few windows whose estimate rested on one bad block
left their worst wire with more remainder than the plain median would
have (1.5 times in TTM-003, 2.7 times in TTM-002); with pooling, no
window did worse than 1.03 and 1.11 times.

The binary is int16 because float32 doubles its size (1.33 TB against
663 GB for TTM-003-48H) for precision the sort does not use. Rounding
moves a sample by at most 0.5 counts (rms 0.29), where the spike-band
noise is about 23 counts. The first four windows were carried on an
int16 copy and compared with the float32 run, next to a float32 rerun
that changed only the random seed used to pick spikes for the template
updates. By the fourth window, 94.5 % (int16) and 94.3 % (other seed)
of the float32 run's accepted spikes were identical, templates were
within 4.0 and 4.8 % of their peak, and the largest change of a unit
with over 10,000 spikes was 2.8 and 3.4 %. The spikes that differ are
borderline admissions: in the first window, those accepted by only one
of the runs have a median matched-filter snr of 5.3, against 6.4 for
spikes both accept.

Units locked to TTM-003's 300-sample cycle or its bursts held 0.17 to
0.32 of each production sort's spikes, on TT1, TT2 and TT15, and one
unit on TT4 in both 48 h recordings was the bursts. Sorted from binaries
with both subtracted, TTM-003-SD1 and TTM-003-48H's first 6 h lost the
units that were mostly these signals, and units on the other tetrodes
kept 0.98 or more of their mean waveforms. Of spikes added at the bursts,
the median kept 0.999 of its size and 0.5 % kept under 0.99, as little as
0.86 on TT4, where a large spike moved its burst's alignment. The cleaned
sort of the 6 h joined three of TT4's units into one with 0.75 of their
spikes and has 7 % fewer spikes in units on TT4 to TT12; sorts of that
session without cleaning also split TT4 differently, but they differ in
their parameters, and sorts of two copies of one binary have not been
compared yet. Aligning the bursts over all
channels between 300 and 6000 Hz left 4 to 6 % of the spikes added at
the bursts under 0.99 of their size, so they are aligned on the carrier
band's power. Units locked to
the cycle stayed on TT1 and TT15 (and TT2 on TTM-003-SD1), with 0.084
and 0.12 of the spikes. In a block of TTM-003-48H with loud periods on
seven tetrodes, detection over the channels outside them found 1,206 of
the 1,208 bursts expected, against 1,065 over all channels.

Studies:
[`investigations/common-reference/`](../investigations/common-reference/README.md)
(the remainder, the estimator, held-out validation, pooling);
[`investigations/carry-bakeoff/`](../investigations/carry-bakeoff/README.md),
sections "The aligned reference on the hybrid", "The aligned
reference over the 48 h" and "An int16 binary";
[`investigations/periodic-signals/`](../investigations/periodic-signals/README.md)
(the subtraction, the sorts from cleaned binaries, the stage).

</details>

## 3. Whitening

- One ZCA whitening matrix per tetrode, W = C^(-1/2), where C is the
  covariance between the tetrode's wires (4 x 4, or 3 x 3 with a wire
  removed) over the samples of the first 300 s that lie more than 30
  samples from any crossing of -4 MAD noise on any of its wires. The
  mean is not subtracted; no regularisation.
- One matrix for the whole recording. Matching reads the traces x
  (samples x wires) as x W and holds each template T (90 x wires) as
  T W.

<details>
<summary>Why</summary>

Whitening makes the noise uncorrelated across a tetrode's wires with
equal variance, so signals shared by all four wires (far-field activity,
artefacts) weigh less in the fit. On the hybrid ground truth, over 12
windows (plain median reference, templates held fixed, rules like
step 5's with the cosine bar at 0.6 unwhitened and 0.5 whitened),
whitening raised small-unit F1 from 0.60 to 0.79 and large-unit F1 from
0.79 to 0.92. A new matrix per
window changed no measure. With the first 300 s matrix, the largest
correlation between two whitened wires stays at 0.15 or less over the
48 h on most tetrodes; TT14 reaches 0.29 from hour 24, and single
windows of TT2, TT5 and TT10 reach 0.21 to 0.23.

Studies: [`docs/reports/2026-10-29_ttm003_carry_bakeoff.md`](reports/2026-10-29_ttm003_carry_bakeoff.md),
sections 6 and 10.

</details>

## 4. Seed templates

- MountainSort5, scheme 2, on window 0, each tetrode separately
  (`ttm.tracking.sort_chunk`): detection threshold 4.5 times the noise
  of MountainSort5's own whitened data (5.5 before 2026-12-07), negative
  peaks, the random sample for MountainSort5's whitening drawn with seed
  42; other parameters at the defaults of MountainSort5 0.5.9. It reads
  the preprocessed binary. A tetrode with bad periods in the window is
  sorted on its stretches clear of them, joined end to end, and the
  spike frames are mapped back (`ttm.carry.sort_window`); a tetrode bad
  throughout the window is left out. Runs started before 2026-12-15 read
  the bad periods as recorded (`seed_cut_bad_periods` in `CarryParams`).
- Templates: the mean of every spike of each unit in the window, from
  the preprocessed binary (not whitened), on its tetrode's wires; the
  snr below is read on the wire where that mean's negative peak is
  largest. Step 5 whitens them (T W). Runs started before f92c627
  (2026-12-16) took up to 500 spikes per unit at random, and 100 for the
  wire
  (`template_max_spikes` in `CarryParams`).
- Units with template snr 4.5 or more (5.0 before 2026-12-07) and 100
  spikes or more are kept (TTM-003-48H: 71 of 74 in `main`; 53 of 59 in
  `main_t55s50`, at 5.5 and 5.0).
- Units of one tetrode whose templates have cosine 0.95 or more (at the
  best shift up to 10 samples) are merged: their spike trains are
  pooled, spikes within 0.3 ms of each other counted once, merging is
  transitive, and the merged unit's template is recomputed (TTM-003-48H:
  58 units after merging; `main_t55s50` 45).

<details>
<summary>Why</summary>

Step 5 follows the units it is given and finds no new ones, so it needs
a starting set from a clustering sorter. MountainSort5 is the lab's
clustering sorter for tetrodes; the comparisons that chose it and its
settings are in `investigations/spike-sorting/`. MountainSort5 splits
some cells into near-identical clusters, which would then compete for
the same spikes in step 5; merging at cosine 0.95 removes them, while at
0.9, 19 % of merges joined two cells (the merged unit broke the
refractory period). The false-merge rate at 0.95 was not measured.

The threshold and the snr floor were 5.5 and 5.0 until 2026-12-07. On
the carry bake-off's template hybrid (21 planted units of 5 to 14 MAD),
the floor of 5.0 dropped three planted units that MountainSort5 at 4.5
put into clusters of purity 0.91 to 1.00, because those clusters had
seed snr 4.90 to 4.98; with both at 4.5 no planted unit was lost, and
the median found and false were 0.972 and 0.012, against 0.971 and 0.018
at 5.5 and 5.0. On TTM-003-48H the seed and re-seeds at 4.5 add units on
the tetrodes with clear units: TT12's 47 (2.1 million spikes, 0.28 of
them within 5 samples of a spike of `main_t55s50`, the sort at 5.5) and
re-seed units on TT8 and TT5 whose events beside the units they resemble
fit two spikes better than one spike of a blended shape. On TT3, TT13
and TT14, which have no live cells, they add 22 small units with 0.61
million spikes, 18 of which step 5 retires in some window.

The template snr's noise is measured as the analyzer stage measures it,
so that a rerun keeps the same units. Until 2026-11-06 it was
SpikeInterface's default, the MAD of 20 random 0.33 s chunks drawn with
a new seed in every process. Over 20 such draws, the median unit's snr
differed between its lowest and highest draw by 9 % in one of the seed
sorts of TTM-003-48H and TTM-003-48H-2 (TTM-003's second 48 h recording)
and by 11 % in the other. In TTM-003-48H the same 53 units passed the
floor of 5.0 in every draw. The two closest to it ranged over the draws
from 5.13 to 5.61 and from 5.05 to 5.24; with the chunked noise they are
at 5.37 and 5.14, and the chunked noise keeps the same 53.
TTM-003-48H-2's seed bank is the same 40 templates with the chunked
noise as with the draw it was made with. On the two windows timed, the
chunked noise took 9 s (TTM-003-48H-2's window 0) and 11 s (its window
12, whitened).

Bad periods are cut out because step 5 drops fits inside them, so a unit
made from a cluster inside them accepts no spike. TTM-002-48H's re-seed
after window 84, with 87 to 342 s of bad periods on seven tetrodes,
added 47 units as recorded, 34 of which have no spike in the run (now
`main_pre_2026-12-16`). With the bad periods cut out the same re-seed
adds 6: the two it also adds as recorded on tetrodes without bad
periods, and four with templates like four of the 11 added by a version
with the bad periods replaced by white noise (shift-cosine 0.92 to
1.00). The run's re-sort, now `main`, also adds 6 units there, on TT3,
TT10, TT12, TT13 and TT15 (two). On three of the seven tetrodes the bad
periods as recorded raised MountainSort5's threshold, through its own
whitening, to 1.19 to 1.68 times its level with them cut out, in units
of the noise outside them. Replacing them with white noise makes
MountainSort5 cluster the noise (clusters of 3,473 to 11,112 events,
none passing the snr floor) and adds two units shaped like the empty
ones. Dropping the bad-period spikes from the clusters after the sort
adds three units from the empty units' clusters, with 110 to 269 spikes
left, and keeps one unit of `main_pre_2026-12-16` (98,227 spikes) whose
events the cut sort puts in clusters like units already carried. On
TTM-003-48H's re-seed after window 48 the run's two additions owe their
admission to the few spikes their clusters had in bad periods; with the
bad periods cut out the re-seed adds four other units, one of which
accepts 106 spikes with 42 refractory rejects over the next two windows.
The comparison was made on re-seeds, with templates from 500 random
spikes; the seed reads its window by the same rule.

Templates come from every spike because SpikeInterface draws each random
sample, of 500 spikes for the template and of 100 for the snr's wire,
from its own generator, unit after unit, so a change in one tetrode's
clusters changed the samples, and so the templates and snr, of the
units after it with more spikes than a sample takes. Cutting 9 s of bad
periods out of TT3 and 3 s out of TT15 in TTM-003-48H's seed window
left MountainSort5's clusters on the other 14 tetrodes unchanged, spike
for spike, yet changed the seed templates of TT4 to TT12 and TT16 as
well, and removed from the bank one of TT4's five units and TT16's only
one; in TTM-003-SD1, cutting 3 s out of TT13 and TT14 changed TT15's
and TT16's. With every spike, the cut changes TT3 and TT15 in
TTM-003-48H and leaves the other tetrodes' templates as they were. The
draw alone also decided a merge: two of TT10's clusters in
TTM-003-48H-2's seed window have template cosine 0.9499 with the draw
its `main` run was made with, so they were not merged, 0.9578 with a
draw over TT10's clusters alone, and 0.9555 with every spike. On the
seed sorts of the `main` runs of 2026-12-10, every spike gives the same
58 seed units in TTM-003-48H (template cosine 0.991 to 1.000 to those
made with the draw, median 0.9987) and 59 in TTM-003-48H-2 against 60
(that merge; the rest 0.987 to 1.000); on a seed sort of TTM-003-SD1
with its bad periods cut out, it gives the same 55 as `main` (0.992 to
1.000). Rebuilt from the `main` runs' re-seed sorts, the re-seeds add
41 units to TTM-003-48H against 44 and 38 to TTM-003-48H-2 against 39.
The four clusters admitted only with the draw have cosine 0.783 to
0.795 to a template of their tetrode with the draw and 0.802 to 0.895
with every spike; in `main` three became units flagged periodic and
one a TT1 unit of 8,416 spikes with ISI-violation ratio 0.81. Building a
seed bank from its MountainSort5 sort took 38 to 56 s and up to 2.0 GB
with every spike, against 13 to 15 s and 1.0 GB with 500, and a
re-seed from its MountainSort5 sort 27 to 38 s against 21 to 28 s, on
a loaded machine
([`investigations/seed-template-sampling/`](../investigations/seed-template-sampling/README.md)).

Studies: [`investigations/spike-sorting/`](../investigations/spike-sorting/README.md),
[`investigations/pipeline-reevaluation/`](../investigations/pipeline-reevaluation/README.md)
and its `template_hybrid/README.md`, and
[`investigations/reseed-bad-periods/`](../investigations/reseed-bad-periods/README.md).

</details>

## 5. Carry-forward matching

For each window in turn, and in each window for each tetrode
separately, with the bank as it stands (window 0 uses the seed bank):

1. Noise: for each template, the MAD noise of the whitened traces
   projected on the unit-length template, over six 10 s blocks evenly
   spaced through the window. A unit that accepted under 100 spikes in
   each of the last 2 windows it was matched in is retired: it is left
   out of the matching, and its template carried unchanged, until a
   window whose index is a multiple of 6, where every unit is matched
   (decided 2026-12-03; `--no-retire` matches every unit, as runs made
   before then did). `bankin_wNN.npz` marks the units matched in
   `matched`. With `--slow-noise` (off by default) the noise is then
   multiplied by a factor per window and tetrode, described below.
2. Matching: circus-omp (SpikeInterface 0.105.4; since 2026-11-08 with
   the fork's fix pinned in `docs/SETUP.md`, in which each selection
   re-fits the nearby selected templates and no template is selected
   twice at one time) on the tetrode's whitened wires with only its own
   templates, other parameters at their defaults (stop after 5
   consecutive failed passes, `omp_min_sps`
   0.1, `relative_error` 5e-5, `rank` 5, `vicinity` 2), in 1 s chunks. A fit's amplitude is its scale relative to the
   template (1 is template size). The lower bound is
   max(0.2, 2.5 x noise / the template's L2 norm), with no upper bound,
   so matching is permissive and the rules below decide. A template is
   selected only where its amplitude estimate is over the larger of 0.25
   and its lower bound, and templates under that are left out before
   circus-omp picks the best template at each sample and the peaks near
   it, so a peak it cannot select does not hide the spikes near it
   (`select_within_bounds` on the spikeinterface fork, decided 2026-12-03,
   checked before picking since 2026-12-04;
   `docs/plans/2026-12-03_spikeinterface_circus_omp_selection_pr.md`).
   With `--no-gated-selection`, as in runs made before then, it is
   selected wherever the estimate is over 0.25, and the bound only decides
   when matching stops and which fits are returned. A fit with an
   amplitude over 10 is set to 1 for the rules below and the template
   update, and is then scored and admitted like any other fit (decided
   2026-11-07; `--no-amp-guard` turns this off; runs made before commit
   30934b7 have no guard). In runs with the guard, `a` in the run's
   `carry/spikes_wNN.npz` holds the amplitude after the guard and
   `a_matched` the matcher's.
3. Admission, in this order:
   1. matched-filter snr 4.5 or more;
   2. the spike time not inside a bad interval of the tetrode (step 1);
   3. cosine 0.5 or more between the template and the
      neighbour-subtracted snippet;
   4. relative floor: among the unit's spikes that passed 1 to 3, take
      those that are lead spikes (counting only those spikes) and lie
      outside laser pulses (onset to offset plus 100 ms). With 30 or more,
      a spike needs an amplitude of at least 0.5 times their median
      amplitude; with fewer, at least 0.5 (half the template's size);
   5. refractory period 1.5 ms per unit: a run of spikes each closer than
      1.5 ms to the previous one keeps only its highest-snr spike, however
      long the run. The carry keeps the others as rejected fits, and the
      analyzer stage puts them in the tetrode's multi-unit unit (step 8).
4. Laser pulses (only with a pulse table and without `--no-pulse-relax`,
   only in windows with pulses). Candidates are fits outside bad
   intervals with matched-filter snr 2.5 or more, amplitude at least 0.3
   times the median of rule 3.4 (0.3 with fewer than 30 lead spikes), and
   cosine 0.5 or more. A unit is a sustained responder in this window
   when its candidates from 15 ms after each onset to the offset number
   20 or more, at least twice the count expected from its candidate rate
   outside the pulses (onset to offset plus 100 ms excluded), with a
   one-sided Poisson p under 1e-4. Starting at 15 ms leaves out the
   onset response, which transient responders share, so the test asks
   whether a unit keeps firing through the pulse. A sustained
   responder's candidates from onset to offset plus 5 ms are accepted,
   and rule 3.5 is applied to its spikes again.
5. Template update, per unit with 100 or more accepted spikes in the
   window: from its accepted lead spikes outside laser pulses (plus
   100 ms), if there are 50 or more, up to 500 chosen at random (seeded by the window number); their
   snippets of the whitened window minus all of the tetrode's accepted
   fits, each with the unit's own fit added back (not re-aligned), are
   averaged, and the new template is 0.8 x the old + 0.2 x that mean.
   Rejected fits are not subtracted here, unlike in the
   neighbour-subtracted snippet.
   It is used from the next window.

Windows do not overlap, and matching does not read across a window's
edges. Fits in the first 30 or the last 60 samples of a window have no
complete snippet and are never accepted, so about 3 ms around each window
boundary is lost. Cost: 8.4 to 9.8 min per window (16 jobs), about 15 h for 48 h.

`--slow-noise` holds the snr floor at a noise level that changes over
hours. It scales the noise itself, so the matching's lower amplitude bound
(5.2) moves with the floor. The noise of 5.1 follows the states its blocks
fall in, and with it the floor: on TT4 to TT12 of TTM-003-48H the median
unit's noise is 1.25 times its NREM level in REM and 1.42 times in the
sleep deprivation. Whether to adopt the slow floor is open
(`investigations/slow-noise-bar/README.md`). The `noise-scale` stage makes
the factors before the carry, from the seed bank's whitened templates and
without a hypnogram (`ttm.slow_noise`):

- It measures each template's noise as in 5.1 on 2 s every 10 s of the
  whole recording, and on the carry's own blocks in each window.
- Per tetrode, pieces that touch a bad period are left out, and the log
  noise is split into a constant per unit and a course the units share
  (median polish).
- The slow level at a window is the 10th percentile of that course within
  6 h of the window's centre, plus one constant per tetrode that puts it
  at the typical noise: the median over the recording of the course minus
  the percentile.
- The factor is the median over the tetrode's units of their noise at the
  slow level over their noise in the window. A tetrode with no unit in the
  bank, or bad throughout the 12 h, takes the median factor of the others.

It writes `noise_scale.csv` (the factors, with the slow level and the
constant), `noise_scale_trace.npz` and `noise_scale_params.json` to the
run directory. The option `--noise-scale CSV` skips the stage of that name
and reads the factors from another table.
The 10th percentile stands for the noise of quiet sleep, so the 12 h have
to hold enough of it; at the recording's ends they are cut to about 6 h.
The stage warns in three cases: a recording shorter than 12 h, tetrodes
with the others' factor, and a slow level that moves on all tetrodes
together by more than 0.12 (natural log) over the recording. That range is
0.08 on TTM-003-48H and TTM-003-48H-2. With the sleep of part of either
recording left out of the measurement, it is 0.13 to 0.19 for gaps of about
11 h or more that start 6 h or later, 0.07 to 0.10 for gaps of 6 to 10 h
(but 0.13 for one just after TTM-003-48H's deprivation), and 0.09 to 0.11
for the first 12 h or the whole recording. So 12 h without sleep at the
start, or a recording without sleep, can pass without a warning, with
factors up to 17 % higher in some windows. Gaps of 6 to 10 h that pass
raise them by up to 7 %.

<details>
<summary>Why</summary>

A clustering sorter run on each window separately has to match its units
across windows while their waveforms drift. Carrying templates forward
keeps each unit's identity, and updating them slowly follows drift.

- One tetrode at a time, against matching all 64 channels in one
  circus-omp run: in a joint run, a spike on one tetrode can be
  suppressed by a larger coincident spike on another, and the search
  stops for the whole probe at once, which hides spikes on quiet
  tetrodes. On the hybrid, per tetrode has higher recall on every
  ground-truth unit (small units 0.732 against 0.681, large 0.929
  against 0.903) at lower precision (0.909 against 0.953, and 0.905
  against 0.941); F1 is 0.811 against 0.794 on small units and 0.917
  against 0.921 on large ones (both with every other choice of this
  document). Over the 48 h, the joint run finds 20 to
  35 % fewer of the light-driven cells' spikes in the first 10 ms after pulse
  onset, and divides one light-driven cell between two units.
- The admission bar is set in noise units (snr) rather than as a
  fraction of each template's size. A fraction of the template admits
  background fits of the right size and, combined with template updates,
  makes templates of units near the bar grow until they lose their
  spikes: on the hybrid under the earlier pipeline, three units' templates
  grew to 1.6 to 1.8 times their injected size and lost their spikes.
  With the bar in noise units, the 0.2 blend does as well as fixed
  templates (below).
- The relative floor compares a fit with the unit's own spikes in the
  same window, not with the template, and removes fits much smaller than
  the unit's typical spike, such as second fits of one spike. Its effect
  alone was not measured. Over TTM-003-48H the matcher made 841 M fits:
  17.5 % were accepted, 77.5 % failed the snr bar or the relative floor
  (recorded together), 3.5 % the cosine, 0.9 % the refractory period, and
  0.5 % fell in bad intervals.
- Amplitude guard: in the two 1 s chunks of TTM-003-48H replayed in
  `investigations/carry-large-amplitudes/`, circus-omp selected an atom
  (one template at one sample) it had already selected, and a later solve
  gave the copies amplitudes of both signs up to millions of times the
  template, of which the output kept one. Whether every large amplitude
  arises this way was not checked; the fix in SpikeInterface is planned
  in `docs/plans/2026-11-07_spikeinterface_circus_omp_pr.md`. Without the
  guard, 3,219 fits of TTM-003-48H and 3,284 of TTM-003-48H-2 were
  accepted with an amplitude over 10 times the median of their unit's
  accepted fits in the window, and the template update subtracted them
  at those amplitudes. Five times in the two recordings a unit's template
  changed by over 0.3 between windows (the norm of the difference over
  the norm before); a replay of each of those windows with such fits set
  to their unit's median kept the template's norm within 1 % of its value
  before. One of the five, unit 2001 of TTM-003-48H-2, got a template 53
  times too large in window 37 and has no accepted fits in the last 29 h
  of that run, now `sortings_carry/main_noguard`. TTM-003-48H-2 sorted
  again with the guard, its `sortings_carry/main` from 2026-11-08 to
  2026-11-09 and `main_stockguard` since, has no template change over
  0.3 between windows, and unit 2001 has accepted fits in every window
  from 13 to 95 in it (`investigations/carry-large-amplitudes/`, "The
  guarded run"). Both recordings sorted with the guard and the fix in
  step 2 have been their `sortings_carry/main` since 2026-11-09
  (TTM-003-48H's until 2026-12-07 and TTM-003-48H-2's until 2026-12-08,
  both now `main_t55s50`; "The fixed matcher" and "TTM-003-48H with
  the fixed matcher" there). Per
  unit and window, the median amplitude of the accepted fits is 0.61 to 1.30
  (1st to 99th percentile, both recordings), so a fixed bound of 10 is 7.7
  to 16.5 times it and does not depend on the window's admission. Of the
  fits over 10 times that median, 96 % and 97 % are over 10; of the fits
  over 10, 87 % and 96 % are over 10 times it. Replayed with fits over 10
  set to 1, the five windows give the five templates within 8e-5 (relative
  norm of the difference) of the replay with large fits set to the median,
  the other templates of those tetrodes within 1.2 %, and the same
  accepted count per tetrode (`investigations/carry-large-amplitudes/`,
  "The guard").
- Pulse rule: a sustained responder firing at 100 to 200 Hz through
  a pulse fires smaller spikes than outside it. On the hybrid (window 0,
  plain median, unwhitened, fixed templates), the injected sustained
  responders' half-size in-pulse spikes were found at 0.13 to 0.29
  recall under the normal rules and 0.60 to 0.63 under the in-pulse
  rule. Relaxing every unit raised the false spikes during pulses on the
  ground-truth units that fall silent in pulses from 2.9 to 11.3 per
  second in total; relaxing only sustained responders, to 3.6. The 15 ms
  start of the count was not compared with others. In TTM-003's earlier
  light sessions, the TT6 sustained responder's first spike came a
  median of 4.4 to 4.8 ms after onset, with modes at 3.5 and 8 ms
  (`subjects/ttm-003/optogenetic_sessions_findings.md`).
- The rule's span after the offset: in TTM-003-48H the sustained
  responders stop firing within a few milliseconds of the offset, and
  the spikes the normal rules accept and the relaxed fits stop together
  (98 % of the TT4 sustained responder's accepted spikes in the 30 ms
  after the offset fall in its first 4 ms). The units then stay nearly
  silent: from 10 to 100 ms after the offset the TT4 sustained
  responder's spikes that pass the normal rules come at 0.07 to 0.24 per
  second, against 15.3 per second away from pulses. With the span to
  100 ms after the offset, the rule admitted 112 fits more than 5 ms
  after the offset over the 48 h. Whether they are the units' spikes
  cannot be told: their cosines (0.50 to 0.58) and their share of the
  units' spikes there resemble the relaxed fits inside the pulse. The
  5 ms span rests on the silence: after the offset there is no firing
  left to rescue, and a lower bar there than in the rest of the time
  outside pulses would make rates after the offset and away from pulses
  incomparable. In TTM-003-48H-2 the rule added 32 small fits to one
  unit in window 0, 18 of them in the 100 ms after the offset
  (`docs/reports/2026-11-05_ttm003_48h2_pulse_response.md`).
  TTM-003-48H was replayed with the 5 ms span (`ttm-sort readmit`). The
  replay also dropped 61 fits inside a bad period, which the rule had
  accepted while its candidates still included bad intervals for fits
  under snr 4.5 (`investigations/pulse-rule-span/`).
- Template update: on the hybrid over 12 windows (plain median,
  whitened, rules of step 5), the 0.2 blend gave
  small-unit F1 0.79 (precision 0.87), replacing the template each window
  0.72 (precision 0.74), and fixed templates 0.79 (0.89). Replacing let a
  small shrinking unit drift onto background spikes (precision 0.02 by
  window 6). Fixed templates were not run over the 48 h; there, the
  templates' cosine between window 0 and the last window has a median of
  0.92, and 20 of the 45 starting units fall below 0.9. Over the 48 h the
  spike times of this pipeline's units stay within 3 samples of the same
  point on their waveforms, where the earlier pipeline, which replaced
  templates each window, moved 9 of its units by 5 samples or more (up
  to 1 ms).

Studies: [`docs/reports/2026-10-29_ttm003_carry_bakeoff.md`](reports/2026-10-29_ttm003_carry_bakeoff.md)
(sections 4 to 10) and
[`investigations/carry-bakeoff/README.md`](../investigations/carry-bakeoff/README.md).

</details>

## 6. Re-seeding

- After every twelfth window (12, 24, ..., 84 in 48 h) except the
  recording's last: MountainSort5 as in step 4 on that window, bad
  periods cut out as in step 4, keeping clusters with template snr 4.5
  or more (5.0 before 2026-12-07) and 100 spikes or more; step 4's merge
  is not applied. Here the snr is taken on the whitened window, templates
  (every spike, as in step 4) and noise alike, and the noise leaves bad
  periods out.
- In MountainSort5's order, a cluster joins the bank if its whitened
  template's cosine (best shift up to 10 samples) to every template on
  its tetrode, including clusters just added, is under 0.8. New units are numbered from 2000 (seed units
  from 0) and matched from the next window, so their spikes in the
  re-seed window itself are not recovered.

<details>
<summary>Why</summary>

Cells can appear, or grow large enough to sort, after window 0.
Re-seeding adds them without disturbing the units already carried, and
the 0.8 bar keeps a drifted copy of a carried unit out. It is stricter
than the seed's 0.95 merge, so a new cell whose template is within
cosine 0.8 of a carried unit's is not added. The interval and the bar
were not tuned. On TTM-003-48H the seed gave 58 units and the seven
re-seeds added 44 (`main`; `main_t55s50`, at 5.5 and 5.0, 45 and 16).

Until 2026-12-15 a re-seed also followed the recording's last window
when its index was a multiple of 12. Its units were never matched:
the runs of TTM-001-48H and TTM-002-48H made before then, whose last
window is 96, have five empty units apiece from it (each session's
`main_pre_2026-12-16`, named `main` until 2026-12-21 for TTM-001-48H
and 2026-12-18 for TTM-002-48H).

</details>

## 7. Export

- The accepted spikes of all windows, as one SpikeInterface sorting in
  `<run>/sorting/`, with `group` (tetrode index) per unit. Spike times
  are sample indices from the recording's first sample.
- After seeding, no unit is merged, split or removed, and every unit
  keeps its id for the whole recording, including units that stop
  firing.
- The sorting does not contain new units' spikes in the window that
  found them (step 6), or spikes within about 3 ms of a window boundary
  (step 5).
- Bad intervals are not attached to the sorting. A tetrode is
  unobserved during its bad intervals, so firing rates and presence must
  be computed with `bad_periods/bad_periods.csv`.

## 8. Analyzer and metrics

Fixed:

- The SortingAnalyzer is built on the binary of step 2, the data the
  sort came from, never on another preprocessing of the session, by
  `ttm-sort analyzer` (below).
- L-ratio and isolation distance are computed on the principal-component
  projections of every spike, not on the analyzer's random draw of spikes
  per unit. On a capped draw every unit with more spikes than the cap
  contributes the same count, so the two metrics describe equal-sized
  samples rather than the recording's mix of spikes and change with the
  cap: on TTM-003-48H the median unit's capped values were 17 to 42 % off
  the all-spike values at every cap from 500 to 20,000 spikes per unit
  (`investigations/analyzer-random-spikes/`). Projecting all 138.7 M
  spikes of that sorting took 2 min with 48 jobs and wrote an 11 GB file.
  SpikeInterface's `run_for_all_spikes` reads traces without
  `return_in_uV`; on a binary whose gain is not 1, such as the int16 binary
  of step 2, the projection therefore has to come from an analyzer in ADC
  counts (`docs/plans/2026-11-04_spikeinterface_pc_metrics_pr.md`).
- d′ and silhouette are computed on the same all-spike projections; they
  also depend on the units' counts in a capped draw (one unit's d′ was 3.8
  from 500 spikes per unit and 1.5 from 20,000). The nearest-neighbour
  metrics are left out: they subsample a tetrode to 10,000 spikes in
  order, so with every spike a unit of 1,813 spikes on a tetrode of
  1.96 M spikes would be represented by about 9.
- Isolation distance is reported as missing for a unit with at least as
  many spikes as the other units on its tetrode together, where it is
  undefined. SpikeInterface returns the distance of the farthest other
  spike there, which on TTM-003-48H ranged from 113 to 102,604 for the four
  such units.
- Waveforms, templates and the PCA fit use up to 5,000 random spikes per
  unit. Against the mean of three 20,000-spike draws, a template's largest
  sample difference is 1.2 % of its peak for the median unit at 5,000 and
  3.8 % at SpikeInterface's default of 500.
- Firing rate, presence ratio, refractory violations and the amplitude
  metrics leave out each tetrode's bad intervals, through SpikeInterface's
  `periods` argument. The sorting has no spikes there (step 5 rejects
  them), so counting that time would lower rates and presence.
- Metrics, correlograms and waveforms will be computed over the whole
  recording, and also per vigilance state once the recording is sleep
  scored, so the two can be compared.

- The noise levels behind snr are, for each channel, the mean MAD of the
  recording's 0.5 s chunks, laid end to end from its start, that fall
  outside its tetrode's bad intervals (decided
  2026-11-05; 10 min on TTM-003-48H). A random draw of 2,000 such chunks
  stays within 1.0 % of that mean on every channel in 95 % of draws, but
  the multi-unit step below magnifies the difference: the stage's first
  draw (seed 0) was 0.3 to 1.1 % low on TT5 to TT12, and gave 3.5 to
  8.6 % more unclaimed events there. SpikeInterface's default, 20 chunks
  from anywhere, overestimated channels of tetrodes with bad intervals by
  up to 166 %, and averaging every chunk, bad ones included, still by up
  to 19 % (`investigations/analyzer-noise-and-duplicates/`). The stage
  computes these noise levels itself, since SpikeInterface's noise-level
  extension cannot leave periods out.
- sd_ratio is SpikeInterface's: the spread of a unit's spike amplitudes
  on its main channel over that channel's standard deviation, from whose
  variance it subtracts an estimate of the variance the unit's own spikes
  add. The standard deviation is the mean over the same chunks as the
  noise levels above, not a draw of its own (decided 2026-11-06).
  SpikeInterface's draw, 20 random 0.5 s chunks with no fixed seed and
  bad intervals included, changes from one process to the next: on a
  10 min slice of TTM-003-48H, builds in three processes gave sd_ratio
  values up to 0.26 apart, and on the whole recording five seeds gave
  standard deviations up to 2.8 times apart on one channel (CH36 of TT1,
  no unit's main channel) and up to 1.10 times apart on the units' main
  channels. On TTM-003-48H the mean over clean chunks gives 0.955 to
  1.073 times the sd_ratio of the build that drew its own (median 1.014).
- sd_ratio keeps the standard deviation rather than the MAD noise.
  sd_ratio is near 1 when a unit's amplitudes vary only as much as
  additive noise makes them vary, so the denominator has to hold what the
  amplitudes hold: the background and the other units' spikes that
  overlap the unit's own, but not the unit's own spikes. The standard
  deviation counts those spikes; the MAD is barely moved by sparse spikes
  and leaves most of them out. The standard deviation is 1.01 to 1.32
  times the MAD noise (1.20 to 1.25 for the median channel of each of
  TT4 to TT6 and TT10, the four tetrodes where it is highest), and
  sd_ratio over the MAD noise, without the subtraction for the unit's own
  spikes, would be 1.02 to 1.32 times the values over the standard
  deviation.
- The merge step of `investigations/spike-sorting/97_production_pipeline.py`
  is not used. It joins same-tetrode units whose templates are similar
  (cosine 0.90 or more) when their cross-correlogram shows a refractory
  dip, and any pair with cosine 0.95 or more. On TTM-003-48H no
  same-tetrode pair outside TT15 has such a dip, and the only pair it would
  join (cosine 0.967) has a cross-correlogram of two independent units.
- The fold step of `97_production_pipeline.py` is not used. It takes
  detected negative peaks of 10 MAD or more that no unit claims (no unit
  of the tetrode fires within 0.5 ms) and adds each to the unit whose
  template it matches best, at cosine 0.8 or more, when that unit has no
  spike within 1.5 ms. Replayed on TTM-003-48H it would add 4,025 events,
  at most 0.019 % of any unit's spikes. They are a median 1.84 times the
  unit's template, and the best template beats the next by a median
  cosine of 0.041 (`investigations/unclaimed-events/`).

- Each tetrode gets one multi-unit unit, holding detected events that no
  sorted spike claims but that look like spikes of the tetrode, and the
  fits that rule 3.5 of step 5 rejected (below). A
  tetrode gets no detected events when no unit of it has the 100 spikes
  in a window that a template needs (below), since its events are then
  never scored: on TTM-003-48H, TT3 (one unit of 34 spikes), TT13 (one
  unit of 429) and TT14 (no unit). The stage also sets no cutoff for a tetrode with
  fewer than 1,000 reference events (below); every scored tetrode of
  TTM-003-48H has 31,082 or more. The multi-unit unit's spikes
  are probably neural but are not assigned to any one sorted unit; rates per
  tetrode pool the sorted and multi-unit units. It follows the multi-unit
  step of `97_production_pipeline.py`, changed as below
  (`investigations/multi-unit-gate/`).
- Events are negative peaks at 5.5 times each channel's noise
  (SpikeInterface "locally_exclusive", radius 40 µm), kept at 7 times or
  more, outside the tetrode's bad intervals, with no sorted spike of the
  tetrode within 0.5 ms. The noise is the stage's per-channel noise level
  above, fixed for the recording. 97 measured it per 1800 s window;
  against that, the fixed noise changes the unclaimed events per tetrode
  of TT5 to TT12 by -14.5 to +30.3 % on TTM-003-48H, and lowers their
  total by 0.2 %.
- An event's score is the best cosine of its trace (1 ms before to 2 ms
  after it, the tetrode's wires) to the templates of the tetrode's units,
  after every sorted spike of the tetrode that reaches that trace has been
  subtracted. Templates are made per 1800 s window: for each unit with 100
  or more spikes in the window, the mean of up to 500 of them. Each sorted
  spike is subtracted as its unit's mean waveform over 3.5 ms either side,
  scaled to it by least squares. Without the subtraction a sorted spike
  inside the trace lowers the score. On TTM-003-48H, 91 to 100 % of the
  unclaimed events with a sorted spike 0.5 to 1.5 ms away keep a trough of
  7 MAD or more once it is subtracted, and their scores rise. Of those
  with a sorted spike after them only whose unsubtracted score lay between
  the unsubtracted cutoffs losing 5 and 10 % (cutoffs as defined next),
  91 to 99 % reach the cutoff losing 10 % after the subtraction.
- The cutoff is set per tetrode, by the stage on each sorting: the score
  that 5 % of the events exactly one sorted spike claims fall below,
  scored the same way with the claiming spike kept. Those events keep
  their units' refractory periods at every score from 0.2 up. There is no
  upper limit; 97's limit of 0.8 would leave out events like those its
  fold step adds. On TTM-003-48H the cutoff is 0.46 to 0.65 on TT5 to
  TT12, against 97's fixed 0.55. One cutoff per tetrode is used rather
  than one per amplitude band, which would admit more events of 7 to 8
  MAD, where the reference events score lower.
- An event also needs a trough of 7 MAD or more after the subtraction. On
  TTM-003-48H 5.9 % of the unclaimed events fall below 7 MAD then. Sorted
  spikes 1.5 to 3 ms before them are 4.3 to 9.0 times as common as 20 to
  50 ms away, and 1.5 to 3 ms after them 2.7 to 6.4 times (31 and 18 times
  on TT9). The step 2 bandpass echoes a spike 2.33 ms either side, so these
  may be crossings that a sorted spike's echo lifted over 7 MAD
  (conjecture). Finding the trough reuses the subtracted trace and took
  0.1 s for one window's 275,000 events. With the mean noise over every
  clean chunk, the multi-unit units hold 1.06 M events on TT5 to TT12
  with the floor (1.12 % of the sorted spikes there, 0.02 to 2.99 Hz per
  tetrode) and would hold 1.11 M without it. The stage's own run on
  TTM-003-48H gives 1,055,773 there.
- The fits that rule 3.5 of step 5 rejected join the multi-unit unit
  (decided 2026-11-07; `mua_refractory` in `AnalyzerParams`,
  `investigations/refractory-rejects/`). They passed rules 3.1 to 3.4, or
  the pulse rule's relaxed criteria. A detected event within 0.5 ms of one
  gives way to it. Until then they were discarded: of the 823,315 in 12 of
  the 96 windows of TTM-003-48H, 2.6 % had a detected multi-unit event
  within 0.33 ms standing in for them. They are 4.9 % of the sorted spikes
  on TTM-003-48H and 4.3 % on TTM-003-48H-2; with them the multi-unit
  units hold 7.85 M and 6.16 M events instead of 1.17 M and 0.61 M, and
  TT3 and TT13 of TTM-003-48H get multi-unit units of 7 and 5 rejected
  fits.
- On the traces of TTM-003-48H, a rejected fit 0.3 to 1.5 ms from the fit
  the rule kept behaves, with that fit, like two events of the template's
  shape. A second copy of the template explains as much beyond one copy
  allowed to shift, widen or narrow as it does in synthetic traces that
  hold the matcher's two fits on background: the median ratio is 0.97 to
  1.02, and 0.97 for accepted spikes 2.0 to 2.6 ms apart. The two copies
  leave a little more misfit than for those accepted pairs, and what one
  spike fitted twice would give was not simulated. The accepted spikes'
  autocorrelograms do not fall below their level at 50 to 100 ms after
  1.5 ms; at 1.5 to 2.0 ms the median over unit-windows is 0.97 of that
  level. Units with many rejected fits may hold two or more neurons whose
  waveforms the tetrode does not tell apart, firing within about 1 ms of
  each other (conjecture). On TT15, whose units follow a signal
  synchronous with the acquisition clock, unit 42's lags come in a comb
  about 0.22 ms apart, and its rejected fits may be its template matched
  one cycle apart on an oscillation (conjecture).
- L-ratio, isolation distance, d′ and silhouette count the multi-unit
  spikes among the other spikes of the tetrode.
- amplitude_cutoff is not computed (decided 2026-11-07;
  `investigations/amplitudes-in-overlaps/`). SpikeInterface 0.105.4 computes
  it from `spike_amplitudes` when the analyzer has no `amplitude_scalings`,
  as here. A spike amplitude is one sample of the trace on the unit's main
  channel, at the spike's frame plus the template's peak offset, with no
  other spike subtracted; a unit's amplitudes are negated when their median
  is negative. Every sorted unit on TT4 to TT12 has amplitudes of 0 or less
  (a median 0.024 % of its spikes on TTM-003-48H and 0.040 % on
  TTM-003-48H-2), and of those spikes, pooled, 91 and 85 % have another
  unit's sorted spike within 1 ms. The metric puts a unit's amplitudes in
  100 bins between their minimum and maximum and smooths the counts. It
  takes the spikes the smoothed histogram holds above the last bin as high
  as the lowest bin as the number missing below the lowest bin, so that the
  upper tail stands in for a lower tail cut off by detection, and returns
  that number over itself plus the unit's spike count, at most 0.5. The
  lowest amplitudes lie far below the rest, so the lowest bin holds a median
  of 2 spikes on TTM-003-48H and 1 on TTM-003-48H-2, and the metric is about
  0: a median of 0.00007 and 0 over the sorted units, at most 0.13 and
  0.0004. Leaving out amplitudes of 0 or less, computed on every spike
  rather than outside bad intervals, gives medians of 0.031 and 0.005 (at
  most 0.42 and 0.15). The lowest bin then spans 0 to about 0.1 and 0.05 of
  the unit's median amplitude, and on TT4 to TT12 79 and 70 % of the spikes
  from 0 to 0.1 of it have another unit's spike within 1 ms. The analyzers
  built on 2026-11-07 still hold the metric.
- noise_cutoff is not computed either (decided 2026-11-07, same
  investigation). SpikeInterface 0.105.4 computes it from
  `spike_amplitudes` when the analyzer has them, so from the same
  one-sample amplitudes. It puts a unit's amplitudes in 100 bins between
  their minimum and maximum and compares the mean count of the bins below
  the 10th percentile with that of the bins above the 75th. When each
  sorted unit's lowest 10 to 30 % of spikes by the carry's fitted
  amplitude are left out, a unit's cutoff changes by a median of -0.04 to
  0.01, as it does when a random 10 to 30 % are left out, and only one
  unit, of 3,679 spikes on TTM-003-48H, reaches IBL's threshold of 5. On
  the fitted amplitudes, leaving out the lowest 10 % lifts 55 of 59 and
  48 of 56 units to 5 or more. The analyzers built on 2026-11-07 still
  hold the metric.

- Units locked to a periodic signal in the recording are flagged, not
  removed (decided 2026-12-07). The manifest's `periodicSignals` names
  each signal, by its period in samples for one on the sample clock and by
  the band its frequency stays in for a free-running one; for TTM-003 a
  300-sample cycle on the acquisition clock and bursts of about 2.5 ms at
  7.7 to 7.8 kHz at 20.04 to 20.09 Hz. In each 300 s block with 50 spikes
  or more (at most 1,000 drawn) the stage takes the resultant length of a
  unit's spikes at the signal's phase, the best over the band for a
  free-running signal, and the same at 1.061 times the frequencies as a
  control. `periodic_locks.csv` holds each one's median over blocks, and a
  unit at 0.6 or more to any signal gets `is_periodic` (with
  `lock_<name>`, a unit property in the analyzer; `ttm.periodic`). On
  TTM-003's sorts, units on the tetrodes with clear units were at 0.036 or
  less to the cycle and 0.074 or less to the bursts, against 0.075 or less
  at the control, units following either signal at 0.61 to 1.0, and units
  with few spikes per block reached 0.32 at the control. 13 of the 127
  units in TTM-003-48H's analyzer are flagged (on TT1, TT2, TT4 and TT15)
  and 9 of 70 in TTM-003-SD1's (TT1, TT2 and TT15). One of them is TT4's
  unit 9 in TTM-003-48H, 2.67 M spikes at 0.93 to the bursts, whose
  autocorrelogram is empty below 49 ms. No multi-unit unit reaches 0.6;
  TT16's is at 0.54 to the cycle in TTM-003-48H. `ttm-viz-bundle` leaves
  flagged units out unless `--keep-periodic`, `ttm-sort periodic` adds the
  locks to a finished run, and `--no-periodic` leaves them out of the
  analyzer stage (`investigations/pipeline-reevaluation/README.md`).
  Since 2026-12-08 the binary stage subtracts these signals (step 2);
  the sorts listed here predate it.
Chosen when the stage was written (2026-11-05), not yet reviewed:

- `ttm-sort analyzer` writes into the run directory `noise_levels.csv`
  (the noise levels above and the mean standard deviation of the same
  chunks),
  `multi_unit/` (each window's scored events,
  and `cutoffs.csv` with each tetrode's events, cutoff, admitted count
  and rejected fits), `sorting_mua/` (the sorting with the multi-unit units),
  `pc_metrics.csv` (the all-spike PC metrics), `periodic_locks.csv` and
  `periodic_params.json` (above), `analyzer_params.json` and
  `analyzer.zarr`. It reuses the noise levels, the scored windows and
  the PC metrics when they exist, and leaves a finished analyzer alone.
- A multi-unit unit's id is 10^d plus its tetrode number, where d is the
  number of digits of the largest sorted id after adding 100 to it
  (10005 for TT5 of TTM-003-48H). The sorting property `is_mua` marks
  these units. They get no PC metrics.
- The analyzer is in µV, each unit sparse to its tetrode's channels; the
  all-spike PC metrics come from a second analyzer, in ADC counts, kept in
  memory and not saved. The analyzer holds random spikes, waveforms (1 ms before to 2 ms after each spike),
  templates (mean, standard deviation and median), the noise levels
  above, spike amplitudes, correlograms (50 ms either side, 1 ms bins),
  ISI histograms (up to 50 ms, 1 ms bins), unit locations (monopolar
  triangulation), template similarity (cosine), template metrics (with
  the multi-channel ones), principal components (5 per channel, of the
  random spikes, for viewing) and quality metrics.
- The quality metrics are SpikeInterface's num_spikes, firing_rate,
  presence_ratio, snr, isi_violation, rp_violation, sliding_rp_violation,
  synchrony, firing_range, amplitude_cv, amplitude_median and
  sd_ratio, all but snr over the periods above,
  plus the four all-spike PC metrics. sd_ratio takes its noise as above
  (`docs/plans/2026-11-04_spikeinterface_pc_metrics_pr.md`, item 5).
- On TTM-003-48H the analyzer holds 75 units: the 60 sorted units
  (147.3 M spikes) and 15 multi-unit units (on TT1 to TT13, TT15 and
  TT16; 10.99 M events), 158.3 M spikes in all. On TTM-003-48H-2 it
  holds 68: the 55 sorted units (137.2 M spikes) and 13 multi-unit units
  (on TT1, TT2, TT4 to TT12, TT15 and TT16; 7.67 M events), 144.8 M in
  all. The analyzers are 1.3 and 1.2 GB. Those of the recordings' first
  runs, now `main_noguard`, hold 76 and 69 units, 146.5 M and 137.7 M
  spikes.
- Built before the rejected fits joined the multi-unit units, with 48
  jobs on a shared machine, the TTM-003-48H noise levels took 10 min,
  the multi-unit events 12 min, the all-spike PC metrics 28 min and the
  analyzer 54 min. Of the 54 min, 43 were the quality metrics. Ten of
  the 14 metric functions select the spikes inside the periods
  themselves, and one selection takes 88 s, which accounts for about
  15 min; where the rest goes was not measured (num_spikes alone took
  208 s). Everything is computed in memory and written to Zarr once, in
  19 s, because SpikeInterface 0.105.4 writes a Zarr analyzer's
  waveforms and amplitudes one second of recording at a time; the
  waveforms were on course for about 100 min that way, against 89 s in
  memory.
- The rebuild with the rejected fits reused the noise levels and the
  scored windows and ran with the default 16 jobs. The all-spike PC
  metrics took 42 min and the analyzer 78 min on TTM-003-48H (62 of
  them the quality metrics), and 27 and 22 min on TTM-003-48H-2 (10 for
  the quality metrics). Why the quality metrics took six times as long
  on TTM-003-48H as on TTM-003-48H-2 was not measured.

Open:

- Why some same-tetrode pairs coincide within 0.1 ms more often than
  chance. On TTM-003-48H, 18 of 76 pairs on TT5 to TT12 do by more than 1 %
  of the smaller unit's spikes (up to 3.8 %), while no pair of units on
  two different tetrodes there does by more than 0.4 %. The coincident
  events carry two waveforms, mostly at amplitudes near the units' own,
  not one spike counted twice, so removing the later spike of each pair
  (as the Allen Institute's Kilosort post-processing does) would not undo
  a double count. Same-tetrode pairs there also fire together 0.3 to
  0.5 ms apart more than pairs on different tetrodes (median 1.52 against
  1.08 times the rate 5 to 25 ms apart). In 8 of the 18 the rate within
  0.1 ms is at most 1.75 times the pair's own rate at 0.3 to 0.5 ms, a
  broad excess; in 8 others it is 1.9 to 4.7 times, in a peak 0.07 to
  0.13 ms wide; 2 more have a high but wider peak. On TT6 and TT11 one
  unit is in every peaked pair of its tetrode (four and three), and its
  events with each partner look like its spike plus that partner's, which
  makes one waveform the template bank lacks, shared by those pairs,
  unlikely (conjecture); a separate missing waveform per partner is not
  excluded. Why these cells would fire within 0.1 ms of each other, and
  what the peak of one pair on TT5 is, is open
  (`investigations/analyzer-noise-and-duplicates/`).

## 9. Curation

Not yet defined beyond the existing viewer (`ttm-curate`,
spikeinterface-gui; `docs/pipeline.md`). Notes for curating a particular
recording live with its subject (for TTM-003-48H,
`subjects/ttm-003/README.md`, "Curation notes").
