---
title: SD1 hybrid of the whole pipeline
updated: 2026-11-22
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

## Checks

On the first minute, with both bands, the hybrid's processed traces minus
SD1's (same steps, no donors), averaged at each donor's planted spikes,
match the donor's own processed spikes with the target's filter applied:
cosine 0.993 to 0.9997, least-squares scale 0.95 to 1.02 (the taper lowers
the segment's ends), and no wire more than 0.3 sample off.
