---
title: Removing the clock cycle and the bursts before sorting
updated: 2026-12-11
---

# Removing the clock cycle and the bursts before sorting

TTM-003's recordings carry two signals that become sorted units: a
300-sample (10 ms) cycle on the acquisition clock
(`docs/reports/2026-10-26_ttm003_bad_periods.md`, section 7) and bursts of
about 2.5 ms at 7.7 to 7.8 kHz on all tetrodes at 20.04 to 20.08 Hz, not
locked to the clock
(`docs/plans/2026-11-22_tetrode_pipeline_reevaluation.md`). Units locked
to them hold 0.17 to 0.32 of each production sort's spikes, on TT1, TT2
and TT15, and one unit on TT4 in both 48 h recordings is the bursts
(`investigations/pipeline-reevaluation/README.md`). Since 2026-12-07 the
analyzer stage flags such units (`ttm.periodic`). The question here is
whether the two signals can be subtracted from the sorting binary before
sorting, without taking from real spikes, and what the sort then finds.

On 2026-12-10 the sorts of the subtracted binaries became each session's
`sortings_carry/main`, and the runs called `main` here were renamed
`main_nosub`; this README names the runs as they were before. The run
directories `seedrep`, `dither_control`, `dither_control_6h` and
`cleaned_6h` were deleted the same day, after their results were written
to `results/`.

Scripts, run from this directory with the workspace's environment
(`PYTHONPATH=../../packages/ttm/src`):

- `characterize.py SORTINGS_DIR OUT_DIR HOURS...` measures both signals in
  60 s blocks of a session's sorting binary (`main/binary`, 300 to 6000 Hz).
  The bursts are found where the 7 to 8.6 kHz power summed over channels
  peaks, on `hp/binary` (SD1) or on the raw store without CH22 (48H,
  `--detect-store`, `--drop`).
- `clean.py` holds the subtraction. Each channel's mean cycle over a block,
  counting cycles from frame 0, is subtracted at every cycle. Each burst's
  snippet (2.5 ms before to 4 ms after its power peak) is aligned to the
  block's mean burst and the mean burst subtracted there.
- `measure.py SORTINGS_DIR OUT_CSV HOURS...` compares variants on 120 s
  blocks: troughs below -4.5 noise per second inside the locked part of the
  cycle, inside bursts and elsewhere, and how much of injected spikes
  (templates of units on TT4 to TT8 and TT10 to TT12, at random times, in
  bursts and in the locked part of the cycle) each variant keeps.
- `clean_binary.py SRC OUT ...` writes a cleaned binary in 60 s blocks,
  with `SRC`'s metadata and a `cleaning.json`. With 300 s blocks and 16
  workers on each of two binaries at once, no block had finished after 13
  min on tononi-2: each worker had spent 736 s in the kernel and 14 s in
  Python, at about 150 µs per page fault, with 7 GB of memory free and the
  rest page cache. With 60 s blocks and 8 workers, 20 min of SD1 took 32
  s, all of SD1 (5.03 h) 417 s, and 48H's first 6 h 1290 s (bursts found
  on the raw store).
- `compare_cleaned.py MAIN_RUN CLEANED_RUN OUT_PREFIX` sets a run sorted
  from a cleaned binary against `main` over the cleaned binary's span, with
  the columns of `../pipeline-reevaluation/native_48h.py` and each unit's
  locks from `ttm.periodic`.
- `bursts_vs_imu.py DETECTION IMU_STORE OUT_PREFIX` finds the bursts as
  `clean.py` does and bins each sample of the headstage IMU
  (`<session>.imu.zarr`, timed by `ttm.imu`'s line through its counter)
  by its lag after the last burst, for samples that repeat the previous
  quaternion (`stale`) and the others.
- `_session.py` builds an experiment's store, its recording without the
  manifest's bad channels, `main`'s preprocessing of it and the
  manifest's periodic signals, as `ttm-sort binary` does.
- `library_check.py EXPERIMENT CLEANED_BINARY OUT_CSV BLOCK_START_S...`
  compares `ttm.periodic_subtraction` with a cleaned binary in chosen 60
  s blocks, with the experiment's bad periods or without them
  (`--no-bad-periods`), and the preprocessing alone with `main/binary`.
- `detect_check.py EXPERIMENT OUT_CSV BLOCK_START_S...` counts the
  bursts found with the 7 to 8.6 kHz power of the raw store summed over
  all channels, over the channels outside their tetrode's bad periods
  and over the tetrodes without one in the block, and the share of kept
  bursts a period apart.
- `alignment_check.py EXPERIMENT BLOCK_START_S OUT_CSV` refines each
  burst's position, within 3 samples of the envelope alignment, by the 7
  to 8.6 kHz band of the traces, and compares what each alignment leaves
  in the burst window.
- `residual_check.py EXPERIMENT CLEANED_BINARY OUT_CSV` compares what
  `main/binary`, a cleaned binary and the stage leave around the bursts
  over a session's first minutes.
- `block_cost.py EXPERIMENT BLOCK_START_S` times one block's
  preprocessing, store read and subtraction.
- `inject_check.py EXPERIMENT HOURS OUT_CSV` adds the mean waveforms of
  `main`'s units on TT4 to TT8 and TT10 to TT12 at random positions
  around the bursts of a 120 s block, to the traces the stage cleans and
  to the raw detection traces, and gives each spike's share kept by the
  stage, how far its burst's subtraction moved, its offset from the burst
  and its tetrode.
- `rule_check.py EXPERIMENT RUN BLOCK_START_S...` gives the stage's counts
  on chosen blocks with its current parameters next to those a finished
  run wrote to `periodic_subtraction.csv`.
- `burst_shape.py EXPERIMENT START_S` gives the bursts' mean waveform at
  1/8 sample on the channel where it is largest: its width, spectral peak
  and carrier peaks.
- `temperature_check.py SESSION_DIR RUN UNIT` sets the rate of a unit
  that is the bursts against the IMU's temperature in 10 min bins.
- `acquisition_probe.py "LABEL|RECORDING_DIR|START_S"...` reads a minute
  of a raw Open Ephys acquisition of any subject: the 7 to 8.6 kHz events
  and their rate, the 300-sample cycle by channel, and with an IMU stream
  its repeats by lag after the last burst, its timestamps about a line
  fitted to them, and where the cycle's trough falls against them.
- `train_probe.py "LABEL|RECORDING_DIR|START_S"...` finds the same
  events in a minute of a raw acquisition at any rate: their median
  interval and how many fall near it, the envelope's spectrum from 5 to
  25 Hz, and from incoherent means the events' width, spectral peak and
  the channels where they are largest.
- `dither_binary.py SRC OUT` writes a copy of an int16 binary with 1
  count added to or taken from 0.25 of its samples, half each way, for a
  replicate sort.
- `dither_recording.py SRC OUT_JSON` writes a SpikeInterface JSON that
  reads an int16 binary with the same dither added as it is read, the
  same for any chunking, so that a whole session can be sorted as a
  replicate without a copy (`ttm-sort`'s stages with `--binary OUT_JSON`
  and this directory on `PYTHONPATH`).
- `robust_align_check.py EXPERIMENT HOURS OUT_PREFIX` aligns the bursts
  of a 120 s block on the 7 to 8.6 kHz power summed over channels (the
  stage's alignment), on the median of the tetrodes' own shifts, on the
  median over tetrodes of their power, or on the sum without the
  tetrodes whose power at a burst is over 1.5, 2 or 3 times their median,
  and gives for each what is left in the burst window and what it keeps
  of the spikes `inject_check.py` adds.
- `replicate_summary.py OUT_CSV LABEL=PREFIX...` sets runs compared with
  `compare_cleaned.py` side by side per tetrode: the change in unit
  spikes, the share of `main`'s unit spikes in none of the run's units
  and the reverse.
- `seed_replicates.py OUT_PREFIX REF_RUN RUN...` matches the seed
  stage's MountainSort5 clusters of several runs on the same first window
  to a reference run's, lists the pairs of clusters near the seed merge's
  cosine, and counts each run's units in the seed bank by tetrode.
- `seed_cluster_check.py GROUP [--timing C] [--extra RUN C] [--sortings
  DIR]` sets the seed clusters on one tetrode in `main` and `subtracted`
  side by side (48H's, or another session's with `--sortings`): their
  mean waveforms on both binaries at the same spike times, what the
  subtraction removed there, and which of one run's clusters holds the
  other's spikes; with `--timing`, one of `main`'s clusters against the
  cycle, the bursts and `main`'s units in window 0; with `--extra`, a
  cluster of a replicate's seed against the bursts and `main`'s clusters.
- `admission_check.py RUN_A RUN_B TETRODE [FIRST-LAST]` gives, for the
  spikes one carry accepts on a tetrode and another does not, the other's
  reasons for rejecting them and their snr and shape cosine in each, and
  for the spikes both accept, how far the two runs' scores differ.

Results are in `results/`. `measure_fit_sd1*.csv` came from `measure.py`
before the two other burst alignments were added, on SD1 blocks at 0.1 and
2.5 h; `measure_align_*.csv` from the version here, on SD1 at 0.1 h and
48H at 1 and 24 h, 120 s each; `inject_check_48h*.csv` from
`inject_check.py` on 48H's block at 1 h with seeds 2, 3 and 4;
`robust_align_*` from `robust_align_check.py` on 48H at 1 and 24 h and
SD1 at 2.5 h, seed 2.

## The two signals

On SD1 (`characterize_sd1_*.csv`, blocks at 0.1, 2.5 and 4.9 h) the mean
cycle has a trough at sample 30 of 3.5 to 4.5 noise sd on TT1, TT2 and
TT15, ringing to about sample 100 and a second deflection near 78; its
peak to peak is 4.5 to 6.8 noise sd there and 0.3 to 1.6 on the other
tetrodes, with the same shape in all three blocks. On TT2 and TT15 the
variance left after subtracting it, in a 31-sample window at phase 72, is
2.05 to 2.80 times that 150 samples later, and the first six principal
components of what is left there hold 0.75 to 0.79 of the excess, so the
cycle also varies from one cycle to the next. On 48H
(`characterize_48h_*.csv`, 1, 24 and 47 h) the trough is at sample 12, 6.6
to 7.2 noise sd peak to peak on TT15, 1.8 to 2.9 on TT1 and TT2, and up to
2.9 on TT14.

Bursts come at 20.05 to 20.08 per second in every block, with every
interval between 48 and 52 ms. Between 300 and 6000 Hz each burst is a
deflection 1.2 ms before its 7 to 8.6 kHz power peak and one 0.9 ms after
it. On 48H they reach 4.9 to 6.6 noise sd peak to peak on TT4 and 2.2 to
5.4 on TT1, TT2, TT8, TT15 and TT16 and up to 5.1 on TT14, the same shape
at 1, 24 and 47 h; on SD1 they reach 1.1 to 2.5 on TT1, TT2, TT4, TT8,
TT15 and TT16. Conjecture: this is why SD1 has no burst unit on TT4. What
varies from burst to burst is small against the noise on both.

## What the subtraction leaves and takes

On two SD1 blocks (`measure_fit_sd1.csv`), subtracting the mean cycle
takes the troughs inside the locked part of the cycle from 70 to 7 per
second on TT1 (4 elsewhere), from 212 to 64 on TT2 (16 elsewhere) and from
297 to 71 on TT15 (18 elsewhere), and keeps 0.999 or more of every
injected spike. A further fit of each cycle to the mean cycle and its time
derivative, per tetrode, takes TT2 to 48 and TT15 to 51 but keeps as
little as 0.75 of a spike injected there (0.77 at the 1st percentile), so
it is not used.

Burst subtraction needs an alignment that a spike can hardly pull.
Aligned over all channels between 300 and 6000 Hz, it left 0.042 (48H)
and 0.062 (SD1) of the spikes injected at bursts under 0.99 of their size
and kept as little as 0.86 of one. Aligned on the 7 to 8.6 kHz power
smoothed over 0.2 ms, it kept 0.998 or more of every spike injected into
the traces it cleans (`measure_align_*_inject.csv`, 442 on SD1 and 876
on 48H) and removes as much: on 48H's blocks at 1 and 24 h, troughs
inside bursts go from 126 to 91 per second on TT4 (88 elsewhere), from 22
to 3.5 on TT14 (1.9), from 25 to 13 on TT16 (8.8) and from 16 to 9.6 on
TT1 (7.5) (`measure_align_48h.csv`). The cleaned binaries use the mean
cycle and the bursts aligned on that power.

Those injected spikes were not in the detection traces, so they could not
move the alignment. Added to the raw detection traces too
(`inject_check.py`, 3,600 spikes in three draws on 48H's block at 1 h),
they moved the subtraction of 0.020 to 0.022 of their bursts by 1 or 2
samples. The median spike kept 0.999 of its size and the 1st percentile
0.995; 0.53 % kept under 0.99 and 0.17 % under 0.95 (0.86 at least), 18
of those 19 on TT4, whose units are the largest, and all at bursts whose
subtraction moved. 0.22 % kept over 1.01 (1.11 at most). Spikes on the
other tetrodes kept 0.987 or more.

Alignments that a spike on one tetrode pulls less did not do better
(`robust_align_check.py`; 1,200 spikes on each of 48H's blocks at 1 and
24 h and SD1's at 2.5 h, where each tetrode's 7 to 8.6 kHz power at the
bursts is 19 to 147 times its median). Moving each burst by the median of
the tetrodes' own shifts, or aligning on the median over tetrodes of
their power, left fewer spikes under 0.99 at 1 h on 48H (0.17 % and
0.08 % against 0.67 %, 0.980 and 0.987 at least against 0.955), the same
or half as many at 24 h (0.50 % and 0.25 % against 0.50 %; 0.956 and
0.955 at least against 0.939), and 0 and 0.17 % against 0.08 % on SD1.
Both moved 22 to 45 % of the bursts from where the summed power puts
them and left more in the burst window on 13 to 16 tetrodes in each
block, by up to 0.008 noise sd (median of shifts) and 0.016 (median of
power), the most on TT14 to TT16. Leaving out of the sum, at each burst,
the tetrodes whose power there is over 2 or 3 times their median left
none out without spikes added; with them, the rule at 3 times changed
nothing in any block and the rule at 2 times changed only 48H's block at
24 h (0.42 % under 0.99 against 0.50 %), so the spikes that moved their
burst's alignment did not make their tetrode's power stand out. At 1.5
times it left a tetrode out at 0.5 to 1.4 % of the bursts without spikes
and 0.58, 0.33 and 0.08 % of the spikes under 0.99. The stage keeps the
summed power.

On the cleaned binaries the cycle's variation from one cycle to the next
stays on TT2 and TT15 (64 and 78 troughs a second in the locked part on
SD1 against 15 and 18 elsewhere, and 55 against 16 on 48H's TT15); units
that follow it are left to the analyzer's flag.

## Sorts on the cleaned binaries

The cleaning subtracted 363,421 bursts from SD1 and 433,238 from 48H's
first 6 h, 1,204 or 1,205 in each 60 s block but the last (partial) one
and minute 44 of 48H (1,063), which ends where loud bad periods begin on
TT2, TT14 and TT16.

SD1 whole (`2026-11-07_09-29-59/sortings_carry/cleaned`) and
TTM-003-48H's first 6 h (`2026-10-20_09-02-12/sortings_carry/cleaned_6h`)
were each sorted with `ttm-sort all --binary` and the options of its
`main`, and compared with `main` (`compare_cleaned.py`; for 48H, `main`'s
spikes in the same 6 h: its first 12 windows come from the same seed with
the same parameters and nothing after them). `waveforms_cleaned.py` gives
what the cleaning took from each of `main`'s units at its spike times.

### SD1

The cleaned sort has 56 units and 10,321,769 spikes against `main`'s 54
and 12,595,819 (`results/cleaned_sd1_*.csv`). Units flagged periodic hold
0.084 of its spikes (6 units) against 0.32 of `main`'s (9 units).

`main`'s units locked to the cycle at 0.70 or more (TT1 unit 0, TT2 units
4 and 5, TT15 units 47, 48, 50 and 51; 3,234,057 spikes) are gone: no
cleaned unit holds more than 0.14 of any one's spikes, and all cleaned
units together at most 0.22. At their spike times the cleaning removed
0.52 to 0.83 of their mean waveform
(`results/waveforms_cleaned_sd1.csv`), so most of each was the mean
cycle. The two locked at 0.61 and 0.62 (TT2 unit 6, TT15 unit 49) keep
0.985 and 0.994 of their mean waveform and come back as cleaned units 8
and 50, locked at 0.62 and 0.60. The cleaned sort also has units locked
at 0.69 to 0.81 that `main` did not have: on TT1 units 0 and 1 (42,497
and 64,520 spikes, 0.04 and 0.001 of them in `main`'s units), on TT2 unit
7 (53,468, 0.16) and on TT15 units 52 and 53 (240,065 and 254,210, 0.35
and 0.25). TT15's unit 51 (371,476 spikes) is locked at 0.58, under the
flag's threshold. Conjecture: these follow the cycle's variation from one
cycle to the next, which the cleaning leaves on TT1, TT2 and TT15.

On the other tetrodes the cleaning took nothing that matters from
`main`'s units: each keeps 0.993 or more of its mean waveform (0.983 or
more on TT3 and TT14, whose units are 32 to 64 µV peak to peak), with at
most 1.1 µV peak to peak removed. Noise levels there fall by under 1% on 9
tetrodes, by 1.2 to 1.3% on TT3 and TT16, 2.0% on TT8 and 4.2% on TT9;
on TT1, TT2 and TT15 they fall by 0.4 to 4.2%, 0.7 to 4.4% and 2.1 to
7.4% (standard deviations by up to 8, 10 and 13%). The units that differ between the two sorts there
are those that also differ between `main` and `main_t55s50`
(`../pipeline-reevaluation/results_native_sd1_checkbefore_main_units.csv`,
where `main` is `t45s45_checkbefore_retire`): TT5 unit 16 (51,558
spikes; 0.27 of them in cleaned units, 0.29 in `main_t55s50`'s), TT12
unit 41 (0.59 and 0.54), TT14 unit 46 and TT10 unit 30. The cleaned sort
adds TT10 unit 34 (65,978 spikes, 0.33 of them in `main`'s units) and
two small units on TT1 (2,785 and 161 spikes), and has four units on TT14
(2,402 to 10,931 spikes) against `main`'s three.

### TTM-003-48H, first 6 h

The cleaned sort has 54 units and 13,722,458 spikes against the 62 units
of `main` with spikes in the first 6 h and their 16,145,316 spikes there
(`results/cleaned_48h6_*.csv`). Units flagged periodic over those 6 h
hold 0.12 of its spikes (4 units) against 0.20 of `main`'s (8 units).

The burst unit on TT4 (`main` unit 9, 312,530 spikes, locked to the
bursts at 0.93) is gone: no cleaned unit or multi-unit unit holds more
than 0.017 of its spikes, and at its spike times the cleaning removed
0.85 of its mean waveform, from 106 to 31 µV peak to peak
(`results/waveforms_cleaned_48h6.csv`). TT8's unit 26 (11,500 spikes,
burst lock 0.50) lost 0.13 of its mean waveform and is gone too (0.33 of
its spikes in cleaned units). On the cycle, `main`'s units locked at
0.88 or more (TT1 unit 0, TT15 units 56, 58, 59 and 60) are gone, with
TT14's unit 53 (12,858 spikes, lock 0.62): cleaned units hold at most
0.35 of any one's spikes, and the cleaning removed 0.13 to 0.82 of their
mean waveforms. TT15's unit 57 (lock 0.66) keeps 0.98 of its mean
waveform and comes back as cleaned unit 50 (lock 0.62). The cleaned sort
has units locked at 0.68 and 0.76 on TT15 (units 49 and 51, 351,915 and
505,350 spikes, 0.42 and 0.41 of them in `main`'s units) and at 0.70 on
TT1 (unit 0, 10,298 spikes).

On TT4 to TT13 `main`'s other units keep 0.997 or more of their mean
waveforms (0.98 or more on TT9 and TT13, with at most 1.6 µV peak to
peak removed outside TT9 and 2.7 µV on it); TT3's three units of 88 to
161 spikes in the 6 h keep 0.93 to 0.97, and TT14's units 54 and 55
0.988 and 0.993. The cleaned sort still splits some of these
tetrodes differently: TT4's units 10, 11 and 12 are one cleaned unit
(unit 10, 835,385 spikes against their 1,106,755), and TT4's multi-unit
unit has 0.174 M events against 0.073 M; TT8's units 27 and 28 are one
(cleaned unit 23); TT6 has 3 units against 4 and TT10 4 against 5. Not
all of the spikes moved: 0.37 of TT4 unit 10's, 0.56 of TT8 unit 28's and
0.36 of TT10 unit 37's are in no cleaned unit, its multi-unit unit
included, and over TT4 to TT12 the cleaned sort has 11.82 M
spikes in units against 12.73 M in `main`'s units without units 9 and 26,
7 % fewer, and 0.84 M multi-unit events against 0.70 M. The cleaning did
not change these units' waveforms. Over the whole session `main` and
`main_t55s50` split TT4, TT6, TT8 and TT10 differently too
(`../pipeline-reevaluation/results_native_48h_checkbefore_main_units.csv`),
but they differ in the seed's thresholds, so they are not a replicate.
TT14's unit 55 (2,971 spikes) is gone (0.03 of its spikes in any cleaned
unit), and TT14's multi-unit unit has 35 events against 88,597. TT3's
multi-unit unit (16,626 events against 37) is flagged periodic.
On TT16, where `main`'s first units are re-seeded ones that start at
6.5 h, the cleaned sort has one from the start (unit 53, 34,067 spikes) with the
template of `main`'s unit 2011 (cosine 0.97). Conjecture: the bursts, 2.2
to 5.4 noise sd on TT16, kept it out of `main`'s seed.

`main`'s noise levels are over all 48 h, so they are not compared here.
The run's first analyzer had wrong duration-based metrics, because bad
periods after the end of the 6 h made unit periods outside the binary;
`ttm.analyzer.unit_periods` was fixed (f414465), the analyzer rebuilt,
and the first one deleted.

### Replicates

A sort of a copy of `main/binary` with 1 count of dither in 0.25 of its
samples (`dither_binary.py`, seed 0) and `main`'s options gives how far
two sorts of one binary differ: `dither_control` for SD1 and
`dither_control_6h` for 48H's first 6 h. On SD1 the stage's own
subtraction was sorted too (`subtracted`, `ttm-sort` at 68103d6). Over
TT4 to TT12, leaving out units flagged periodic (`replicate_summary.py`;
`results/dither_control_sd1_*.csv`, `results/subtracted_sd1_*.csv`,
`results/dither_48h6_*.csv`):

| sort against `main` | unit spikes | `main`'s unit spikes in none of its units | `main`'s units with under 0.8 of their spikes in its units |
|---|---|---|---|
| SD1 replicate | +1.7 % | 3.6 % | 0 of 32 |
| SD1 cleaned | -0.6 % | 5.7 % | 2 |
| SD1 subtracted | -1.6 % | 5.9 % | 2 |
| 48H 6 h replicate | -0.3 % | 6.1 % | 0 of 40 |
| 48H 6 h cleaned | -7.2 % | 11.1 % | 5 |

On SD1 the two units are TT5 unit 16 and TT12 unit 41 in both the cleaned
and the subtracted sort, and the subtracted sort also has three units on
TT9 against two. All three come from the seed. The seed reads only the
first 30 min, and a copy of those 30 min without dither gives `main`'s
seed sort and bank exactly, so four more copies of each of `main/binary`
and `subtracted/binary`, dithered with seeds 1 to 4, were put through the
seed stage alone (`seed_replicates.py`,
`results/seed_replicates_sd1_*.csv`). Units in the seed bank:

| tetrode | `main/binary`: `main`, seed 0, seeds 1 to 4 | `subtracted/binary`: `subtracted`, seeds 1 to 4 |
|---|---|---|
| TT4 | 3 4 3 3 4 4 | 3 3 3 4 4 |
| TT5 | 5 5 4 4 4 5 | 4 5 4 4 4 |
| TT9 | 2 2 2 3 2 3 | 3 2 3 2 2 |
| TT10 | 5 5 5 5 5 6 | 5 6 5 6 6 |
| TT11 | 5 6 5 5 5 4 | 5 5 5 5 5 |
| TT12 | 5 5 5 4 4 4 | 4 4 4 5 5 |

TT6, TT7 and TT8 have the same units in all eleven. On TT12 the seed's
merge at shift-cosine 0.95 joins the clusters that are `main`'s units 41
and 42 at 0.943 to 0.956 on `main/binary` and 0.947 to 0.951 on
`subtracted/binary`; on TT9 two clusters are at 0.940 to 0.960 and 0.945
to 0.957. On TT5 the cluster that is unit 16 (3,285 spikes in the 30 min)
is found in 3 of the 6 seeds of `main/binary` and 1 of the 5 of
`subtracted/binary`; where it is missing, the cluster of unit 15 has its
spikes. So on SD1's clear tetrodes the subtracted sort differs from
`main` as two seeds of one binary do, and which units a sort has there
turns on dither. SD1's sort ends after 11 windows, before the first
re-seed (after window 12), so a unit the seed leaves out is not found
later; re-seeding would add unit 16, whose whitened template is at
shift-cosine 0.74 or less to the others on TT5, under the 0.8 it needs.

On 48H four dithered copies of the first 30 min of each of `main/binary`
and `subtracted/binary` (the stage's subtraction, written by `ttm-sort`
at 16497af, whose library differs from 615b25c's only in a docstring)
went through the seed stage alone in the same way
(`results/seed_replicates_48h_*.csv`). Units in the seed bank, with
those of the 6 h replicate (seed 0) and of the 6 h cleaned sort:

| tetrode | `main/binary`: `main`, seed 0, seeds 1 to 4 | `subtracted/binary`: `subtracted`, seeds 1 to 4 | `cleaned_6h` |
|---|---|---|---|
| TT4 | 5 6 3 3 3 3 | 5 3 5 5 3 | 2 |
| TT5 | 5 5 5 5 5 3 | 5 5 5 5 5 | 5 |
| TT6 | 4 3 3 6 4 5 | 4 6 4 3 3 | 3 |
| TT7 | 4 4 4 4 4 3 | 4 4 4 4 4 | 4 |
| TT8 | 3 3 3 3 3 3 | 1 1 1 1 1 | 1 |
| TT10 | 5 5 4 4 5 4 | 4 5 5 4 5 | 4 |
| TT11 | 5 6 6 5 5 5 | 6 5 5 6 6 | 5 |
| TT14 | 3 3 3 3 3 3 | 2 2 2 2 2 | 2 |

TT3, TT9, TT12 and TT13 have the same units in all twelve. On TT4 to
TT7, TT10 and TT11 the five seeds of `subtracted/binary` stay within
the counts of the six of `main/binary`; on TT4 the other five seeds of
`main/binary` have 6 (seed 0) or 3 units against `main`'s 5. TT8 and
TT14 change with the binary in every seed (`seed_cluster_check.py`,
`results/seed_cluster_check_48h.txt`).

On TT8 one of `main`'s four MountainSort5 clusters (2,297 spikes in the
30 min, largest on CH39, the channel the subtraction changes most there)
keeps time with the bursts: 0.67 of its intervals are within 30 frames
of a multiple of their period (0.04 by chance), 0.68 of its spikes are
within 5 samples of spikes of TT4's burst unit 9, and at its spike times
the subtraction removes a mean of up to 161 counts, against 5 or less at
the other clusters'. It became `main`'s unit 26 (0.74 of that unit's 377
spikes in window 0 are within 5 samples of the cluster's). The seeds of
`subtracted/binary` do not have it. The other three clusters have the
same mean waveforms on both binaries (cosine 0.9999 or more), but
MountainSort5 divides their spikes differently on `subtracted/binary`: a
cluster of 6,214 spikes, with 0.13 of cluster 41's and 0.29 of cluster
43's, is at shift-cosine 0.955 to 0.960 to the clusters that hold the
rest of 41 and 43, and the seed's merge at 0.95 joins every cluster in
such a chain, so 41, 42 and 43 become one unit. On `main/binary` 41 and
42 merge (0.965 to 0.969) and 43 is under 0.93 to both; it is `main`'s
unit 28, whose spikes the 6 h cleaned sort puts in one unit with unit
27's. On TT14 the clusters of `main/binary` carry part of the bursts (up
to 52 counts of mean removed at their spikes, and peaks a quarter lower
after the subtraction) and those of `subtracted/binary` do not. The full
`subtracted` sort's first re-seed, after window 12, adds a unit on TT8
(unit 2006). Over windows 13 to 20, 0.75 of its spikes are within 5
samples of spikes of `main`'s unit 28, and 0.65 of unit 28's are within
5 samples of its. In those windows `main`'s unit 26 has 106,285 spikes,
0.72 of them in the subtracted sort's unit 26, which holds 0.95 of unit
27's.

To have whole sorts that differ only in the seed bank, each of these
seed banks was carried through the first 6 h of the binary it came from,
without dither (`seedrep/main_s1_6h` to `main_s4_6h` and
`seedrep/sub_s1_6h` to `sub_s4_6h`, `main`'s options, `ttm-sort` at
6865867 or ac97c14, which differ only in `investigations/`, reading the
binary through a 6 h frame slice). `seedrep/subtracted_6h` is the full
`subtracted` sort's first 12 windows, exported over the same 6 h. A
carry from `main`'s own seed bank through the frame slice gives `main`'s
window 0 exactly. Over TT4 to TT12, leaving out units flagged periodic
(`results/seedrep_48h6/`, `results/replicates_48h6.csv`):

| sort against `main` | seed bank | unit spikes | `main`'s unit spikes in none of its units | the same without TT8 | `main`'s units with under 0.8 of their spikes in its units |
|---|---|---|---|---|---|
| 6 h replicate | dithered `main/binary`, seed 0 | -0.3 % | 6.1 % | 6.5 % | 0 of 40 |
| `main_s1_6h` | `main/binary`, seed 1 | -4.9 % | 8.7 % | 9.5 % | 2 |
| `main_s2_6h` | `main/binary`, seed 2 | -3.7 % | 8.2 % | 8.8 % | 4 |
| `main_s3_6h` | `main/binary`, seed 3 | -2.6 % | 8.1 % | 8.8 % | 3 |
| `main_s4_6h` | `main/binary`, seed 4 | -6.5 % | 9.9 % | 10.7 % | 7 |
| `subtracted_6h` | `subtracted/binary`, no dither | -2.0 % | 8.4 % | 7.5 % | 3 |
| `sub_s1_6h` | `subtracted/binary`, seed 1 | -1.5 % | 7.0 % | 5.9 % | 3 |
| `sub_s2_6h` | `subtracted/binary`, seed 2 | -2.3 % | 8.2 % | 7.2 % | 3 |
| `sub_s3_6h` | `subtracted/binary`, seed 3 | -4.4 % | 8.9 % | 8.0 % | 3 |
| `sub_s4_6h` | `subtracted/binary`, seed 4 | -3.5 % | 7.9 % | 7.0 % | 2 |
| `cleaned_6h` | cleaned binary, no dither | -7.2 % | 11.1 % | 10.4 % | 5 |

Most of the spread follows how many units the seed bank has on TT4, TT5
and TT10, on both binaries. On TT10 the sorts whose bank has 4 units,
against `main`'s 5, have 0.15 to 0.17 of `main`'s TT10 unit spikes in
none of their units, and those with 5 have 0.06 to 0.07. On TT4 the
sorts with 3 units, against `main`'s 5, have 0.09 to 0.15, and those
with 5 or 6 have 0.05 to 0.07. On TT5 `main_s4_6h`'s bank has 3 units
against 5, and the sort has 0.28. Two tetrodes differ in all five sorts
of `subtracted/binary` and in none of the five of `main/binary`. On TT8
0.16 to 0.17 of `main`'s unit spikes are in none of the units, against
0.02 to 0.03. The sorts have one unit where `main` has units 27 and 28,
with 1.08 M to 1.09 M spikes against 1.29 M, and 0.44 to 0.47 of unit
28's 310,870 spikes are in any of their units. On TT9 the sorts have the
same four units as `main`, each matched to one of `main`'s, with 11 to
12 % more spikes (-0.8 to -2.8 % on `main/binary`), and 3 or 4 of their
four units have under 0.8 of their spikes in `main`'s units. In windows
0 to 11 of `main` and the full `subtracted` sort (`admission_check.py`,
`results/admission_check_48h6.txt`), 25,630 of the 110,008 spikes
`subtracted` accepts on TT9 are within 5 samples of no spike `main`
accepts. `main` fitted all but 5 of them and rejected 19,335 at the
shape floor (cosine 0.445 to 0.498 from the 10th to the 90th percentile;
0.502 to 0.540 in `subtracted`) and 6,124 at the snr floor. At the
spikes both runs accept, `subtracted`'s shape cosine is a median 0.005
higher (-0.017 to 0.029). 0.66 of the TT9 spikes `main` accepts have a
shape cosine under 0.55, 0.05 above the floor. On TT7 the share is 0.21,
and the two runs trade 32,218 of 807,128 spikes at the floors and end
within 108 of each other. So TT9's units sit at the shape floor, and a
small change in the traces moves many of their spikes across it; nothing
here says which run's TT9 units are right. TT9 has the largest cycle of
TT4 to TT12, 1.7 noise sd from peak to peak on CH25
(`results/characterize_48h_channels.csv`). Conjecture: removing it
raises the shape cosine of TT9's spikes.

On 48H the full `subtracted` sort (its binary written by `ttm-sort` at
16497af, the carry resumed at 819c4c8 after the server's shutdown, with
the library unchanged) was compared with `main` over
the whole session (`results/subtracted_48h_*.csv`). Over TT4 to TT12,
leaving out units flagged periodic, it has 0.6 % fewer unit spikes than
`main`, 7.1 % of `main`'s 108.7 M unit spikes are in none of its units
(8.4 % over the first 6 h), and 6.8 % of its unit spikes are in none of
`main`'s. Each tetrode gives 0.29 to 1.21 points of the 7.1. Of `main`'s
51 units, 8 have under 0.8 of their spikes in its units: TT9's unit 32
(0.74) and 7 units that `main`'s re-seeds added. `main`'s 11 re-seeded
units on these tetrodes give 0.88 points of the 7.1. It has no unit for
TT4's burst unit 9 (0.02 of whose spikes are in its units). On TT8 the
sort still has one unit from the seed (unit 26) where `main` has units
27 and 28, and the re-seed after window 12 adds unit 2006. The sort's
unit 26 holds 0.78 of unit 27's spikes and 0.90 of `main`'s unit 26's,
which in the first 6 h has 11,500 spikes locked to the bursts at 0.50
and over the session 2,529,281, locked at 0.06. Unit 2006 holds 0.77 of
unit 28's spikes, and each of `main`'s three keeps 0.91 to 0.93 of its
spikes in the sort's units. On TT9 the sort's units 27 to 30 have 12 %
more spikes than `main`'s units 29 to 32 (1,489,019 against 1,324,712),
as all five 6 h sorts of `subtracted/binary` had.

A replicate of 48H's whole session, `dither_full`, was sorted from
`subtracted/binary` read through `dither_recording.py`'s dither (seed 0,
a different draw from `dither_binary.py`'s), with `subtracted`'s options
(`ttm-sort`'s seed stage at 53679e4 and the later stages at f432f79,
with the same library as `subtracted`'s at 16497af). It was compared
with `subtracted` (`results/dither_full_48h_*.csv`) and with `main`
(`results/dither_full_vs_main_48h_*.csv`) over the whole session; these
files were written after the runs were renamed, so their `main` is
`subtracted` here and their `main_nosub` is `main`.
`results/replicates_48h_full.csv` holds the three comparisons by
tetrode. Over TT4 to TT12, leaving out units flagged periodic, the
replicate has 0.7 % fewer unit spikes than `subtracted`, 7.3 % of
`subtracted`'s unit spikes are in none of its units (against 7.1 % of
`main`'s in none of `subtracted`'s), and 6.81 % of its unit spikes are
in none of `subtracted`'s. This one sort of `subtracted/binary` with
dither thus differs from `subtracted` about as much as `subtracted`
differs from `main`. Against `main` the replicate has 6.75 % of `main`'s
unit spikes in none of its units. Of `subtracted`'s 45 units, 6 have
under 0.8 of their spikes in the replicate's units: four seed units of
1.7 to 3.1 M spikes (TT4's unit 11 at 0.78, TT5's 16 at 0.69, and TT11's
35 and 39 at 0.79 and 0.77) and two re-seeded units of 645 and 930
spikes. `subtracted`'s 6 re-seeded units on these tetrodes give 0.50
points of the 7.3. TT5 and TT11 give 1.54 and 1.88 points, against 0.83
and 1.21 of the 7.1 between `main` and `subtracted`: the replicate's
seed has 4 units on TT5 where `subtracted`'s has 5, and 4 on TT11 where
it has 6. On TT8 the two sorts of `subtracted/binary` agree (0.41
points; `subtracted`'s units 26 and 2006 keep 0.98 and 0.94 of their
spikes in the replicate's units), though their seeds differ: the
replicate has two units from the seed on TT8, which over the session
hold 0.90 of `main`'s unit 26's spikes and 0.72 of unit 27's, and 0.86
of unit 28's. Against `main` the replicate's TT8 gives 1.15 points, as
`subtracted`'s does (1.14). On TT9 the replicate's units 28 to 31 (each
matched to one of `main`'s units 29 to 32) have 1,468,130 spikes, 10.8 %
more than `main`'s four, and `subtracted`'s units 27 to 30 keep 0.85 to
0.90 of their spikes in the replicate's units. On both tetrodes the two
sorts of `subtracted/binary` change from `main` alike; one replicate is
one draw of dither, not the spread of such sorts. The run directory was
deleted on 2026-12-11.

On 48H-2 the full `subtracted` sort (`ttm-sort` at 615b25c, resumed at
819c4c8 after the server's shutdown, with the library unchanged but for
its module docstring) was compared with `main` over the whole session
(`results/subtracted_48h2_*.csv`). Over TT4 to TT12, leaving out units
flagged periodic, it has 0.5 % more unit spikes than `main`, 7.2 % of
`main`'s unit spikes are in none of its units, and 5 of `main`'s 41
units have under 0.8 of their spikes in its units (0.58 to 0.80). It has
no unit for TT4's two burst units, 12 and 13, which are locked to the
bursts at 0.94 and 0.93. Four dithered copies of the first 30 min of
each binary went through the seed stage as on 48H
(`results/seed_replicates_48h2_*.csv`). Units in the seed bank:

| tetrode | `main/binary`: `main`, seeds 1 to 4 | `subtracted/binary`: `subtracted`, seeds 1 to 4 |
|---|---|---|
| TT1 | 2 1 5 1 1 | 5 5 3 5 6 |
| TT2 | 4 4 4 3 4 | 4 4 4 4 5 |
| TT4 | 5 6 5 6 5 | 3 5 5 5 3 |
| TT5 | 5 4 5 5 4 | 4 4 4 4 4 |
| TT6 | 4 1 4 4 4 | 4 4 4 4 4 |
| TT7 | 4 3 4 4 4 | 4 4 4 4 4 |
| TT9 | 2 2 3 3 2 | 2 4 2 3 2 |
| TT10 | 4 4 4 4 5 | 6 5 4 5 3 |
| TT11 | 6 6 6 5 5 | 5 6 5 6 6 |
| TT12 | 6 7 7 6 6 | 5 6 6 6 7 |
| TT15 | 5 5 4 4 3 | 3 2 2 2 3 |
| TT16 | 3 3 3 3 4 | 2 2 3 3 3 |

TT3, TT8, TT13 and TT14 have the same units in all ten. On TT5 to TT12
no tetrode changes with the binary in every seed, and the seeds of
`subtracted/binary` fall outside the range of those of `main/binary`
only for TT9's 4, TT10's 6 and 3 and TT12's 5, by one unit each. On TT4
every seed of `main/binary` has one or two clusters of the bursts (in
`main`'s, two of 12,791 and 15,489 spikes, with 0.98 and 0.95 of their
intervals within 30 frames of a multiple of the bursts' period), which
become units 12 and 13, and no seed of `subtracted/binary` has them.
Leaving those out, and the cluster described next, TT4 has 3 or 4 units
in every seed of both binaries (`seed_cluster_check.py --sortings`,
`results/seed_cluster_check_48h2.txt`). At the spikes of those two
clusters the subtraction leaves a mean trough of -109 and -181 on
A1_CH64, against -463 and -527 before (noise 90 to 92). In three of the
four dithered seeds of `subtracted/binary`, TT4 has a cluster of about
1,575 spikes, 0.60 of them within 5 samples of spikes of the second
burst cluster, with 0.33 of its intervals within 30 frames of a multiple
of the bursts' period (0.04 by chance) and a trough of -453 on A1_CH64
(-501 at the same times before the subtraction). So the subtraction
leaves part of TT4's bursts on 48H-2. Conjecture: in those seeds the
largest of what it leaves makes the cluster; its trough is deeper than
the mean left at the burst clusters' spikes, so it may also hold spikes
that coincide with bursts. The full `subtracted` sort's only TT4 unit
locked to the bursts is unit 2037 (2,591 spikes, re-seeded after window
84, locked at 0.19 against 0.06 for TT4's other units).

The 48H-2 seed banks were carried through the first 6 h of their
binaries in the same way (`seedrep/main_s1_6h` to `main_s4_6h`,
`seedrep/sub_s1_6h` to `sub_s4_6h` and `seedrep/subtracted_6h` under
`2026-11-03_09-01-38/sortings_carry`, `ttm-sort` at 5216ff0 for the
carry and 6cebd6c for the export and analyzer, which differ only in
`investigations/`). Here too a carry from `main`'s own seed bank through
the frame slice gives `main`'s window 0 exactly (`seedrep/check_main_w00`).
Over TT4 to TT12, leaving out units flagged periodic
(`results/seedrep_48h2_6h/`, `results/replicates_48h2_6h.csv`):

| sort against `main` | seed bank | unit spikes | `main`'s unit spikes in none of its units | the same without TT5 | `main`'s units with under 0.8 of their spikes in its units |
|---|---|---|---|---|---|
| `main_s1_6h` | `main/binary`, seed 1 | -1.6 % | 7.0 % | 6.6 % | 5 of 35 |
| `main_s2_6h` | `main/binary`, seed 2 | +1.6 % | 4.7 % | 5.2 % | 1 |
| `main_s3_6h` | `main/binary`, seed 3 | +0.9 % | 4.5 % | 4.8 % | 2 |
| `main_s4_6h` | `main/binary`, seed 4 | +1.2 % | 5.2 % | 4.5 % | 2 |
| `subtracted_6h` | `subtracted/binary`, no dither | -0.1 % | 6.9 % | 6.5 % | 3 |
| `sub_s1_6h` | `subtracted/binary`, seed 1 | +1.6 % | 6.4 % | 6.0 % | 2 |
| `sub_s2_6h` | `subtracted/binary`, seed 2 | -0.3 % | 5.7 % | 5.1 % | 2 |
| `sub_s3_6h` | `subtracted/binary`, seed 3 | +1.4 % | 6.2 % | 5.7 % | 2 |
| `sub_s4_6h` | `subtracted/binary`, seed 4 | -1.7 % | 6.9 % | 6.6 % | 2 |

`main_s1_6h` is high because its bank has 1 unit on TT6 and 3 on TT7,
against 4 and 4; 0.41 and 0.12 of `main`'s unit spikes there are in none
of its units. Against `main_s2_6h` to `main_s4_6h` the five sorts of
`subtracted/binary` have 1.6 points more on average: 0.66 from TT5, 0.22
each from TT10 and TT12, where the seed banks of `subtracted/binary`
have 3 to 6 and 5 to 7 units against 4 or 5 and 6 or 7 for
`main/binary`, 0.22 from TT4 and 0.13 from TT8. On TT5 `main`'s unit 19
(256,534 spikes in the 6 h) keeps 0.92 to 0.95 of its spikes in the
sorts whose bank has 5 units on TT5 and 0.55 to 0.58 in those with 4,
which are 2 of the 4 other seeds of `main/binary` and all 5 of
`subtracted/binary`. The unit comes from a MountainSort5 cluster of
2,832 spikes in the 30 min, largest on A1_CH57. No two of TT5's clusters
are at a shift-cosine of 0.93 or more in any seed, so where it is
missing it was never formed rather than merged away, and in
`subtracted`'s seed 0.20 of its spikes are in another cluster and the
rest in none. Its intervals are within 30 frames of a multiple of the
bursts' period no more often than by chance (0.039 against 0.040), its
spikes are spread evenly over the phase of the 300-sample cycle, the
subtraction removes a mean of at most 1.8 counts at them, and its mean
waveform is the same on both binaries (cosine 0.9998;
`results/seed_cluster_check_48h2.txt`). So it is a cluster that dither
alone can make or lose, as SD1's TT5 unit 16 was, and five seeds of each
binary are too few to say whether the subtraction makes it less likely.
Over the whole session 0.79 of unit 19's 1,756,119 spikes are in the
full `subtracted` sort's units: 0.47 in the full sort's unit 16, which
also holds 0.39 of `main`'s unit 15's spikes, and 0.15 in unit 2014,
which the re-seed after window 24 adds. On TT4 and TT8 every sort of
`subtracted/binary` has more of `main`'s unit spikes in none of its
units than any sort of `main/binary` does (TT4 0.063 to 0.070 against
0.042 to 0.055, TT8 0.027 to 0.031 against 0.012 to 0.018). Without TT4,
TT5 and TT8 the five sorts of `subtracted/binary` have 5.2 to 7.3 % and
the four sorts of `main/binary` from other seeds 4.8 to 7.6 %. On TT8
`main` and the full `subtracted` sort trade spikes at the admission
floors in windows 0 to 11 (`admission_check.py`,
`results/admission_check_48h2.txt`): 34,075 of the 1,145,158 spikes
`main` accepts are within 5 samples of no spike `subtracted` accepts,
and 40,892 of `subtracted`'s 1,151,975 are within 5 samples of none of
`main`'s; the other run rejected 25,232 and 31,474 of them at the snr
floor or the relative floor (`docs/sorting_pipeline.md`, step 5.3.4) and
7,727 and 7,338 as refractory. In those windows `subtracted` accepts 0.6
% more TT8 spikes than `main`, so there the spikes it leaves out are
matched by others it takes in.

## Both signals keep time with the headstage IMU

The headstage's IMU is a Bosch BNO055, read by the acquisition board at
100 Hz (`docs/developer_notes/imu.md`). 2.8 % of SD1's IMU samples and
4.8 % of 48H's repeat the previous quaternion exactly. On SD1
(`results/bursts_vs_imu_sd1_lags.csv`, 363,421 bursts on `hp/binary`),
0.80 of the repeats fall 580 to 630 frames after a burst's power peak, a
window that holds 0.035 of the IMU samples; inside it 0.65 of the
samples repeat, against 0.006 outside it. On 48H's first 2 h
(`results/bursts_vs_imu_48h_2h_lags.csv`, 144,319 bursts on the raw
store without CH22) the same window has 0.55 repeats against 0.071
outside it and holds 0.22 of the repeats; longer runs of repeats make up
most of the rest. The window is 19 to 21 ms after the burst, not during
it. So the chip returns its previous output when it is read at one point
of the burst cycle, and the bursts keep time with the chip's own clock.

The 300-sample cycle keeps time with the board's reads of the chip. On
`ttm.imu`'s line the IMU samples fall at frame 87.9 of the cycle in 48H,
61.2 in 48H-2 and 107.7 in SD1, and the cycle's trough on TT15 (60 s of
`main/binary` at 1 h and at 4 h) at frame 12, 286 and 31 to 32: 75.2 to
76.7 frames before the IMU sample in all three, and within 8 frames of
that on TT1 and TT2. The IMU timestamps themselves sit 29 to 34 frames
before a line fitted to them for samples read up to 700 frames after a
burst, and up to 85 frames after it in some later 100 to 200 frame
windows of the burst cycle (`acquisition_probe.py`), so their floor is
the steadier mark. In a minute of each of TTM-002's acquisition of
2026-09-24, TTM-003's three sessions and two of TTM-004's
(`results/acquisition_probe.txt`), the cycle's trough on the channel
where it is largest comes 44.3 to 45.2 frames before that floor, against
74.6 to 79.4 frames before the line.

The same minutes have the bursts at 20.04 to 20.07 Hz, 0.998 to 1.000 of
their intervals within 2 ms of a period, and the cycle largest on CH22
(11.1 to 22.1 noise sd peak to peak), with CH20 and CH18 among the five
largest. In each, 0.65 to 0.94 of the IMU's repeats fall 550 to 650
frames after a burst, where 0.33 to 0.38 of the samples repeat, against
0.002 to 0.014 elsewhere. The Calibration acquisition (2.7 min) has all
of this too, with the cycle at 13.5 to 14.2 sd on CH18, CH20 and CH22,
0.27 of its IMU samples repeating, and the trough 37.1 frames before the
floor. It was recorded with the headstage on the bench, off the animal,
after its cable was unplugged and plugged in again so that the chip
restarted: 30 s still, about 5 s on each of its six faces, then waved in
a figure-8. Its bursts are there from its first second (`train_probe.py`,
`results/train_probe.txt`), so the acquisition began after the chip had
started them. On CH22 they are 4.1 to 4.2 ms wide at half their
envelope's height, at the same spectral peak, 7,750 Hz, as on CH64 in
TTM-002 and TTM-003-48H, where they are 1.9 to 2.0 ms wide.

TTM-001's acquisitions have no IMU stream and no 20 Hz train, but a train
at 9.875 to 9.880 Hz (`train_probe.py`, 60 s of each of the three of
2026-05-19 and the two of 2026-05-27, and of the first of 2026-05-27 at
five more times over its 28 h), which is what I remember of that animal.
0.993 to 1.000 of its intervals are within 2 ms of the median, 101.2 to
101.3 ms. They spread over 3,035 to 3,041 samples, and over the 28 h the
rate moves between 9.8747 and 9.8777 Hz, so the train does not keep time
with the board's samples. Its events are 0.23 to 0.27 ms wide at half
their envelope's height, with their power's spectral peak at 8,250 Hz
(125 Hz resolution). The same headstage was on every animal, as far as I
remember, and TTM-002's acquisition of 2026-09-24, made with the same
plugin version (1.0.2) as TTM-001's but with the IMU stream, has the
20.04 Hz train of 1.9 ms bursts. TTM-001's 300-sample cycle is 1.58
noise sd peak to peak on CH25 and 0.93 or less elsewhere
(`acquisition_probe.py`), against 0.11 for a 301-sample control.

Bosch's datasheet (BST-BNO055-DS000-18, revision 1.8, section 3.6.3,
table 3-14) gives the magnetometer's input rate as 20 Hz in the fusion
modes that use it (NDOF, NDOF_FMC_OFF, COMPASS), against 100 Hz for the
accelerometer and gyroscope, and table 3-7 (section 3.5.1) runs it in
forced mode with 15 X/Y and 16 Z repetitions. The chip runs from an
internal 32 kHz clock unless an external crystal is set up (section
5.5). The magnetometer's datasheet (BST-BMM150-DS001-05, revision 1.4,
section 4.2.4) puts a forced measurement at about 145 µs per X/Y
repetition, 500 µs per Z repetition and 980 µs more; it measures X and Y
with FlipCore elements and Z with a Hall element (Bosch Sensortec's
community forum). On 48H at 1 h (`burst_shape.py`, 2,403 bursts, on
TT14's CH10, where the mean burst is largest at 6.65 noise sd peak to
peak) the mean burst is flat-topped, 2.06 ms wide at half its envelope's
height and 2.93 ms at a tenth, with 16 carrier peaks above 0.7 of the
largest and one at 0.35, most 129 to 133 µs apart, and its spectral peak
at 7,775 Hz. Over 48H the bursts' rate follows the IMU's temperature
(`temperature_check.py` on `main`'s burst unit, TT4 unit 9;
`results/temperature_48h.txt`): in 10 min bins it runs from 20.048 to
20.071 Hz with the temperature between 31.7 and 37.0 degrees, Pearson
0.65 and 0.68 for changes over 1 h, 4.1 mHz (200 ppm) per degree, with a
step down at 34 h that the temperature does not take.

Conjecture: the bursts are the chip's magnetometer measurements, 16 or 17
carrier cycles at about 130 µs where the datasheets give 15 X/Y
repetitions at about 145 µs; the 0.2 to 0.4 % by which they run fast of
20 Hz, and their rate's change with temperature, fit the internal clock
and not a crystal; and the cycle is the board's reading of the chip,
which leaves TTM-001's weaker cycle on another channel unexplained.
TTM-001's acquisitions, with the IMU stream off, have neither the 20 Hz
bursts nor the large cycle on CH22, which fits both, and have instead a
9.88 Hz train of events a tenth as wide, which fits a chip that measures
on another schedule when the board does not set it up for fusion; what
it does at 9.88 Hz is not known. They differ from the later acquisitions
in animal, implant and date as well, so the test that remains is a few
minutes on the bench with the IMU stream on and then off, or in a fusion
mode without the magnetometer (IMU), changing nothing else, or a probe
on the BNO055's supply during the bursts.

## In the pipeline

`ttm-sort binary` subtracts both signals from the referenced traces
before they are rounded (`ttm.periodic_subtraction`, since 2026-12-08).
It is `clean.py` with the bursts aligned on their power, with three
additions: a burst is kept only if its interval to a neighbouring burst
is within 2 ms of a period of 20.04 to 20.09 Hz; cycles and bursts that
overlap a tetrode's bad periods are left out of that tetrode's means; and
channels inside their tetrode's bad periods are left out of the detection
power and its threshold. Bursts are found on the store without the
manifest's bad channels in every session. A channel with fewer than 500
cycles outside its tetrode's bad periods in a block, or a tetrode with
fewer than 50 bursts, keeps the signal there (66adba1; before it, 1
cycle and 10 bursts), since a mean over N takes 1/N of a spike on one of
them. Counted from the bad periods, that leaves the cycle in 4 more
tetrode-blocks of 48H and 2 of 48H-2 and the bursts in 1 more of 48H.

Over SD1 the stage (at 68103d6) found 363,361 bursts, 60 fewer than
`clean_binary.py`, all in the block that holds the 3 s bad period of all
tetrodes at 4,747 s, where no channel is left to detect them. It
subtracted 363,333. Until 77d7358 a burst that overlapped any bad period
needed both neighbours a period away; in the block at 8,700 s, with a
bad period on TT13, that left 9 of 1,204 bursts where one neighbour
leaves 7, and at 12,720 s, with one on TT1, 5 where it leaves 3
(`rule_check.py`). The peaks left there are 4.5 ms or more off a period
on both sides.

In 48H's blocks at 1 h and 5 h, which hold no bad period, the stage's
output differs from `binary_cleaned` by at most 1 count, in 0.24 to 0.26
of the samples (`results/library_check_48h.csv`): `clean_binary.py`
subtracted from the rounded `main/binary`, the stage from the traces
before rounding. A burst the train filter left out would have kept its
mean burst, 7.0 noise sd peak to peak on TT4
(`results/alignment_check_48h.csv`), so it left out none there. The
preprocessing alone differs from `main/binary` by 1 count in under 0.005
% of the samples.

The block at 44 min holds loud periods of 51 to 60 s on TT1 to TT4,
TT14, TT15 and TT16. Detection over all channels found 1,065 bursts
there of the 1,208 expected, and detection over the channels outside
those periods found 1,206, all a period apart
(`results/detect_check_48h.csv`). So on TT5 to TT13 the stage subtracts
bursts that `binary_cleaned` left in: 2.5 to 5.8 counts rms of
difference, where `clean_binary.py` removed 5.4 to 15.3. With the bad
periods ignored, the two differ on those tetrodes by 0.50 to 0.53 counts
rms (`results/library_check_48h_no_bad_periods.csv`). TT1 and TT15 are
inside loud periods for the whole block and the stage leaves them as
they were, where `clean_binary.py` subtracted 152 and 16 counts rms.

On SD1, where `binary_cleaned` found the bursts on `hp/binary`, the
stage found all 1,208 and 1,209 expected in the blocks at 6 min and 2.5
h (`results/detect_check_sd1.csv`). Over SD1's first 3 min, the rms in
windows around the bursts over the rms in the same windows half a period
later is lower after the stage than in `binary_cleaned` on all 16
tetrodes, by 0.0001 to 0.0145 (TT16 1.017 against 1.032, and 1.112 in
`main/binary`; `results/residual_check_sd1.csv`).

Refining each burst's position within 3 samples of the envelope
alignment by the 7 to 8.6 kHz band of the traces moved 0.54 of the
bursts in 48H's block at 1 h. It left more in the burst window on 15
tetrodes, by up to 0.014 noise sd, and 0.0003 sd less on TT6, against
1.03 to 1.29 sd after the envelope alignment
(`results/alignment_check_48h.csv`), so the stage keeps the envelope
alignment. The stage's tests use synthetic bursts whose slow part is in
the traces and whose 7.8 kHz carrier is in the detection traces only, as
in the pipeline, where the traces are low-passed at 6000 Hz. With the
carrier in the traces, the envelope alignment put 0.09 to 0.16 of the
synthetic bursts 2 samples off, half a carrier period, so a signal whose
carrier lies inside the sorting band would need another alignment.

On one 60 s block of 48H, in four runs with tononi-2's load average at
117 to 150, the block's preprocessing read at once took 25 to 57 s (26
to 40 s in the 1 s chunks the stage used before), reading the store 2.5
to 3.3 s and the subtraction 5.5 to 8.6 s, with 5.2 GB at peak
(`block_cost.py`).

## Outcome

Subtracting each block's mean cycle and its bursts aligned on their 7 to
8.6 kHz power removes the units locked to those signals (on 48H TT4's
burst unit and, in the first 6 h, TT8's unit 26, locked to the bursts at
0.50; on 48H-2 TT4's two burst units; and the units locked to the cycle
at 0.70 or more on SD1 and 0.88 or more on 48H). On SD1 and 48H the
other units on TT3 to TT14 keep 0.98 or more of their mean waveforms,
but for TT3's three units of 88 to 161 spikes on 48H (0.93 to 0.97). On
48H-2 the subtraction leaves part of TT4's bursts (a mean trough of -109
and -181 at the burst clusters' spikes, against -463 and -527 before); 3
of 4 dithered seeds there have a cluster that keeps time with the
bursts, and the full sort one unit of 2,591 spikes locked to them at
0.19. Units locked to the cycle remain on TT1 and TT15 (and TT2 on SD1)
and hold 0.084 (SD1) and 0.12 (48H, 6 h) of the cleaned sorts' spikes,
so cleaning does not replace the analyzer's flag. On the clear tetrodes,
TT4 to TT12, the sorts of the subtracted binaries differ from `main`
about as much as sorts from other seeds of `main`'s binary do (section
"Replicates"). On SD1 the subtracted sort has 5.9 % of `main`'s unit
spikes in none of its units, against 3.6 % for a replicate, and the
seed's merges near its cosine of 0.95 go either way with dither on both
binaries. Over the first 6 h the five sorts of `subtracted/binary`, each
from a different seed, have 7.0 to 8.9 % on 48H and 5.7 to 6.9 % on
48H-2, and the sorts of `main/binary` from other seeds 6.1 to 9.9 %
(five) and 4.5 to 7.0 % (four). On both binaries most of that spread
comes from how many units the seed finds on a few tetrodes. Two of 48H's
clear tetrodes change with the subtraction in all five 6 h sorts of
`subtracted/binary`. On TT8 the seed no longer has the burst cluster
that became `main`'s unit 26 and joins units 27 and 28 into one, so
about half of unit 28's spikes are in no unit until the first re-seed,
after window 12, adds a unit that holds 0.65 of unit 28's spikes in
windows 13 to 20. On TT9, whose units' spikes sit at the shape floor,
the sorts accept 11 to 12 % more spikes. TT14, where the bursts are
large, has 2 units in the seed against 3. On 48H-2 every subtracted sort
leaves more of `main`'s unit spikes out on TT4 and TT8 than any sort of
`main/binary` does (6.3 to 7.0 % against 4.2 to 5.5 %, and 2.7 to 3.1 %
against 1.2 to 1.8 %), and TT5's unit 19 needs a seed cluster that 3 of
the 5 seeds of `main/binary` form and none of the 5 of
`subtracted/binary`, a difference five seeds of each cannot tell from
chance. Over whole sessions the subtracted sorts have 7.1 % (48H) and
7.2 % (48H-2) of `main`'s unit spikes in none of their units. One sort
of 48H's `subtracted/binary` with dither has 7.3 % of `subtracted`'s in
none of its units, so it differs from `subtracted` about as much as
`subtracted` differs from `main`. It differs from `subtracted` most on
TT5 and TT11, where its seed has fewer units. It changes from `main` on
TT8 and TT9 as `subtracted` does: on TT8 one unit holds most of `main`'s
units 26 and 27, and on TT9 the four units matched to `main`'s units 29
to 32 have 11 % (replicate) and 12 % (`subtracted`) more spikes.
Since 2026-12-08 the pipeline subtracts both in the binary stage
(section "In the pipeline").
