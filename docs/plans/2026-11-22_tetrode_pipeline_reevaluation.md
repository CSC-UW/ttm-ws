---
title: Re-evaluating the tetrode sorting pipeline
updated: 2026-12-11
---

# Re-evaluating the tetrode sorting pipeline

Every stage of `docs/sorting_pipeline.md` is open to change. The
question is which choices still hold once they are judged with what the
peel matcher's development measured on these tetrodes, and with sorts
made end to end without the software low-pass. The work and its scripts
are in `investigations/pipeline-reevaluation/`. Peel is read, unchanged,
from `~/projects/spikeinterface-circus-omp-notes/wobble/design/`, and
each run copies its two source files into the run directory with their
md5s.

## Why now

- Hybrid tests that inject copies of templates gave the wrong ranking of
  matchers. With template copies, peel with temporal whitening found
  0.06 to 0.09 more injected spikes than the other matchers at 0.39
  false per injected spike; with real single spikes it found 0.14 to
  0.18 fewer, until its template ends were ramped
  (`design/real/hybrid_snip/summary.txt`). The carry bake-off's hybrid,
  on which spatial whitening, per-tetrode matching, the admission
  floors and the 0.2 blend were chosen, injected moved seed templates
  with jitter (`investigations/carry-bakeoff/`). None of those choices
  has been tested with real spikes. The aligned reference and
  per-tetrode matching also rest on real-data measures (spikes on the
  silent tetrodes, the light-driven cells' spikes), which stand.
- The 6000 Hz low-pass empties the band above 6 kHz; a temporal
  whitening filter then raises that band about 40 times, and the cut
  ends of the 90-sample templates become their largest feature (37 % of
  the whitened energy in the first and last 8 samples, against 1.9 %
  with the 300 Hz high-pass alone). Template SNR and separation from
  the nearest neighbour do not change with the band
  (`design/real/lowpass/summary.txt`). The headstage's analog upper
  cutoff is 7.6 kHz (`settings.xml`).
- After the spatial whitening, neighbouring samples correlate at 0.81 to
  0.85, so noise on a fitted amplitude is about twice what a formula
  that assumes white noise gives (`design/real/SUMMARY.md`). The
  pipeline whitens across wires only.
- Seed templates are means of 500 random spikes and the update averages
  neighbour-subtracted lead spikes. Neither was compared with the mean
  of isolated spikes, which peel's tests used; a per-sample median was
  worse than a mean under temporal whitening.
- On Neuropixels, errors of grouping (cells split or merged by the
  clustering) moved scores more than the choice of matcher
  (`design/s3_diag/`, `design/heldout/`), and letting a weak unit's
  template follow its own fits made it slide into the background
  (`design/diag_fit_real.py`). The per-tetrode matching study saw small
  units' templates shrink toward noise over 14 windows
  (`investigations/per-tetrode-matching/`).

## Evidence

Two kinds, weighed together.

1. A hybrid of the whole pipeline. Real spikes of donor units from
   TTM-003-48H and TTM-003-48H-2 are added to TTM-003-SD1 before any
   filtering, so every variant's filter, reference, whitening,
   detection, clustering and matching meet them as they meet native
   spikes. Hybrid binaries are written to `/Volumes/scratch`.
   - Whole donor trains: each donor spike's own snippet at its own time,
     isolated or not, so refractoriness, bursts, slow amplitude change
     and state dependence come along. Each snippet carries the donor
     tetrode's noise and neighbouring spikes; at 20 Hz with 170-sample
     snippets about 11 % of the target's samples get doubled noise
     variance.
   - Snippets are cut from the donor's raw store after its own wire
     alignment and added with the target wires' offsets put back, so
     the target's alignment treats them as its own spikes. Wires are
     permuted onto the target tetrode.
   - The pipeline is never given a donor's template. Sorted units are
     matched to planted trains by a rule fixed before any run is scored;
     splits and merges are reported apart from recall and precision,
     and found spikes are always reported with false ones.
   - Negative control: two look-alike donors planted on one tetrode,
     which must come out as two units.
   - The recipe and scoring are fixed before looking at results, and
     some donors and target tetrodes are held out.
   - Limits: truth is only as good as the donor's sorting; the donors'
     missed small spikes are absent, so bursts are tested too kindly;
     pulses and bad periods travel with donor times and are excluded on
     both sides.

   An injection test shows how stages fail more reliably than it ranks
   them: donor units may be poorly isolated, and "isolated" is defined
   by what a matcher found.

2. Checks on the real recording, per variant: spikes rejected by the
   refractory rule and pairs under 1.5 ms before it; the light responses
   of the known transient and sustained responders; spikes on the
   tetrodes without live cells (TT3, TT13, TT14, TT16); unit stability
   across windows; and what the spikes that differ between two variants
   look like.

Quality metrics of sortings made on different bands are computed on one
common recording, since SNR, amplitudes, noise levels and PC features
change with the band. SpikeInterface's own PC metrics use a capped
random draw and are not compared between sortings; the analyzer stage's
all-spike PC metrics are, with units of similar size (the unit's
covariance makes D² read high by about (n-1)/(n-p-2) for n spikes), and
remembering that each unit's metrics depend on its neighbours on the
tetrode.

## Stages and what is tried

| Stage | Now | Tried |
|---|---|---|
| Filter | 300-6000 Hz, Butterworth order 5, zero phase | 300 Hz high-pass only; later order 3 |
| Reference | aligned median | kept; low priority |
| Whitening | ZCA per tetrode from the first 300 s | temporal whitening as well; one whitening for detection, clustering and matching |
| Seed | MountainSort5 on window 0, its own whitening, threshold 5.5 | the same on the new band; MountainSort5 on the pipeline's whitened traces; SpikeInterface sorting components; Kilosort 4 (the pinned fork has the `check_CCG` fix) |
| Templates | mean of 500 random spikes; update 0.8 old + 0.2 neighbour-subtracted mean | mean of isolated spikes; length 90 against 128 |
| Matcher | circus-omp with the LocOMP fix | peel (ends ramped over 8 samples at 300-6000, none on the high-pass band) |
| Admission | snr 4.5, cosine 0.5, relative floor 0.5, refractory 1.5 ms per spike | floors re-derived for peel; a refractory test on groups of spikes |
| Windows | 30 min, re-seed every 12 | later |

Peel as it stands fits 0.05 to 0.58 of the driven units' events inside
TTM-003-48H's pulses ("Results: in-pulse spikes on TTM-003-48H");
SD1 was sorted without the pulse rule (`--no-pulse-relax`), so it is
unaffected.

## Order

1. Band against matcher on SD1, everything else as now. Done for the
   real recording and for the hybrid's first 2 h (below).
2. Build the hybrid and its scorer, and check the scorer on the current
   pipeline, first on the first one or two hours of SD1. Done
   (`investigations/pipeline-reevaluation/hybrid/`).
3. From the better cells of step 1, one stage at a time, starting with
   the seed sort and the template update.
4. Confirm on a 48 h recording. A high-pass binary of TTM-003-48H is
   about 660 GB, more than `/nvme` has free.

## First results: SD1, band against matcher

All four sorts use SD1's pulse table with `--no-pulse-relax` and the
same bad periods. `main` is the production sort of 2026-11-10; the carry
code has not changed since. `peel` uses `main`'s binary, whitening and
seed bank; `hp_peel` uses `hp`'s.

| Run | Band | Matcher | Units | Fits | Accepted |
|---|---|---|---|---|---|
| `main` | 300-6000 | circus-omp | 39 | 68.4 M | 11.12 M (16 %) |
| `peel` | 300-6000 | peel, ends ramped | 39 | 10.4 M | 8.33 M (80 %) |
| `hp` | 300- | circus-omp | 42 | 69.3 M | 11.40 M (16 %) |
| `hp_peel` | 300- | peel, no ramp | 42 | 15.8 M | 9.10 M (58 %) |

- With the same bank, 91 % of peel's accepted spikes lie within 0.4 ms
  of an accepted circus-omp spike of the same unit in both bands, and
  peel holds 68 % (300-6000) and 73 % (high-pass) of circus-omp's.
  Per unit, peel's count is a median 0.69 and 0.76 of circus-omp's.
  Which side is right is not known from this.
- Peel's rejected fits are mostly the cosine rule on the high-pass band
  (26 % of its fits, against 11 % at 300-6000). Of its 4.18 M cosine
  rejections, 3.20 M are on TT1, TT2 and TT15 (tetrodes with small units
  only, or bad signal) and 0.54 M on TT3 and TT16, nearly all within 2 ms
  of the periodic bursts below; the live tetrodes TT4 to TT12 have 0.43 M,
  against 0.37 M for peel at 300-6000. Circus-omp on the high-pass band
  has the same excess on TT1, TT2 and TT15.
- The high-pass seed sort found fewer units on live tetrodes TT10 (3
  against 5), TT11 (5 against 6) and TT7 (2 against 3), and one more on
  TT1, TT2, TT12 and TT15. Matched by spike times, one `hp` unit on TT7
  holds 93 % and 66 % of two `main` units; on TT10 two `main` units are
  mostly gone, 34 % and 42 % of their spikes in neighbouring `hp` units;
  on TT11 the lost unit is `main`'s worst isolated (L-ratio 3.2); on TT12
  one `main` unit is split between two `hp` units (55 % and 31 %).
- Per 100 accepted spikes, the refractory rule rejects 0.3 to 3.3 fits on
  TT4 to TT12 with peel and 1.0 to 6.5 with circus-omp; fewer with peel on
  each of those tetrodes, in both bands.
- On the high-pass band the seed sort found one unit on TT3 (none at
  300-6000) and two more on TT16. All three fire at multiples of 49.8 ms
  and lock to one frequency, 20.07 Hz (resultant length 0.97 to 0.99 in
  300 s); of their intervals, 6, 4 and 1 are under 10 ms; their rates
  rise through the recording (TT3: 1,018 spikes in window 0, 13,583 in
  window 9), and together they hold 355,000 spikes in `hp`. The
  frequency drifts from 20.069 to 20.071 to 20.067 Hz over the five
  hours, so it is not locked to the acquisition clock. The IMU stream's
  timestamps are exactly 100 Hz on that clock, which says nothing about
  the IMU's own oscillator. Each event is a burst of about 2.5 ms at 7.7
  to 7.8 kHz (81 to 84 % of the mean waveform's power above 6 kHz) on all
  16 tetrodes at once. High-passed and unreferenced, its envelope is 57 to
  129 counts per tetrode; the aligned median reference lowers that to 20
  to 54 (to 54 from 57 on TT16), and the 7 to 8.6 kHz power during a
  burst stays 4.1 times that between bursts. It became units only on TT3
  and TT16, which have no live cells. Conjecture: they are the headstage
  IMU's magnetometer measurements, at 20 Hz in the BNO055's fusion mode,
  since the IMU repeats its previous output when read 580 to 630 frames
  after a burst (`investigations/periodic-signals/`, "Both signals keep
  time with the headstage IMU"). Conjecture: they are also the noise
  bump at 7.5 to 8.1 kHz in peel's noise measurements. Wire shifts and
  gains fitted in a 6.5 to 9 kHz band instead of 300 to 6000 Hz leave as
  much of the bursts (2.6 to 3.2 times the power between bursts, against
  2.8 to 3.0, in three 20 s blocks) and 1.6 to 4.7 times more 300 to
  6000 Hz power between them, so the reference as it is built cannot
  remove them; blanking them or subtracting a burst template would be
  the alternatives.
- Carry time with the machine at a load of about 140 of 224: peel 0.7 to
  4.1 min of matching per window, circus-omp 3.9 to 4.8 min.
- Of circus-omp's accepted spikes, 32 % (300-6000) and 28 % (high-pass)
  have no peel spike of the same unit. They are not mainly small: 7 % of
  them have a fitted amplitude under 0.6 of the template (peel's lower
  bound) and 56 % have 0.8 or more. At 300-6000 peel rejected 2.1 M of
  its 10.4 M fits, fewer than the 3.6 M circus-omp spikes it lacks, so at
  least 1.5 M of those are events peel did not fit.

## First results: the hybrid, SD1's first 2 h, dev set

The tables are in `investigations/pipeline-reevaluation/hybrid/README.md`
and `results_h2_dev.csv`.

- The seed sort is the first stage to fail. MountainSort5 gave the
  look-alike pair one cluster in both bands, the smallest donor (SNR 3.6
  in its own sort) never became a unit, and on the tetrode where two
  strong donors were planted, two of SD1's five units lost their identity.
- The carry's shape rule (cosine 0.5) causes most of the misses: 3 to 24 %
  of planted spikes with circus-omp and 4 to 43 % with peel, more on the
  high-pass band. Replayed without it, peel's false hardly rises and peel
  finds as much as circus-omp or more at about the same false on most
  donors at 300 to 6000 Hz; circus-omp needs the rule to hold false down.
- The rule's cosine is taken over the whole 90-sample, 4-wire snippet,
  so noise lowers it and it acts partly as a second snr floor. On
  TTM-003-48H-2's window 0 (`shape_floor_snr.py`) it rejects 22 % of the
  fits with snr 4.5 to 6 that pass the snr floor, 2 % at 6 to 8 and none
  above 8, and SD1 without donors is the same.
- The hybrid overstates the rule's cost. Planted snippets carry the
  donor's noise on top of SD1's: at snr 6 to 14 their residual energy is
  1.3 to 2.0 times that of SD1's own fits on the same tetrode (4.5 and 7.5
  times on groups 1 and 15; group 2 has no SD1 fits there). There the
  donors' fits fall under the cosine of 0.5 in 0 to 7 % of cases in their
  home sorts and in up to 98 % planted. Comparisons of variants that
  differ in the shape floor are biased toward dropping it; what the floor
  costs on real spikes is open.
- Neither matcher finds more on the high-pass band once the shape rule is
  set aside.
- Of the seed sorters tried (MountainSort5 at thresholds 5.5 and 4.5, with
  wider snippets, and on the carry's whitening; Kilosort 4; Tridesclous2
  and Lupin without their preprocessing), none keeps the look-alike pair
  apart, though a linear discriminant on 12 principal components separates
  its spikes at 0.96, and none finds the smallest donor. The discriminant
  is given the labels; on the same features isosplit6 separates the pair
  at 0.95, as a two-component Gaussian mixture does, which points
  MountainSort5's merge to what it clusters rather than its merge test.
  Those snippets are cut where each donor's own sort placed its spikes;
  cut where MountainSort5 placed them the discriminant reaches 0.82 (see
  "Results: laser pulses and a split test"). The
  held-out pair is harder (discriminant 0.85; isosplit6 one cluster,
  mixture 0.56). MountainSort5 at
  4.5 disturbs SD1's own units least where donors are planted; the others
  merge donors or lose units.
- MountainSort5 at 4.5 with peel and no shape floor finds the most on the
  live target tetrodes (d07 0.90 with false 0.02, d04 0.84 with 0.02,
  against 0.86/0.03 and 0.84/0.13 in production) and adds false on group
  15, where two units take the same spikes.
- Spikes of two units of one tetrode within 0.5 ms of each other are 1.8
  to 6 times more common than the units' rates predict, on SD1 as on the
  hybrid, fewer with peel. Keeping the higher-snr spike of each pair
  lowers false but loses found, because that spike is often the wrong
  unit's; assigning such a spike is a question for the matcher.
- Over 2 h, the template update changes nothing measurable.

## Results: the hybrid of all of SD1, dev and held-out

`investigations/pipeline-reevaluation/hybrid/README.md`, `results_h5.csv`.
Over the six donors of each split that are not look-alike pairs, median
found and false:

| Run | dev | held-out |
|---|---|---|
| production (MountainSort5 5.5, circus-omp, shape floor 0.5) | 0.865, 0.149 | 0.697, 0.431 |
| MountainSort5 4.5, peel, no shape floor, 300-6000 | 0.908, 0.200 | 0.803, 0.185 |
| the same, high-pass only | 0.861, 0.222 | 0.760, 0.197 |

- At 300 to 6000 Hz the two changes find as much as production or more on
  every held-out donor, with less false on five of the six; on the dev set
  they add false on group 15, where two units take the same spikes.
- The high-pass band gains nothing: it lost one held-out donor to other
  units and merged a dev donor with SD1's own unit.
- Both look-alike pairs are one unit in every run, and the two smallest
  donors (SNR 3.6 and 4.3 in their own sorts) are found at 0.05 and 0.31
  at best.
- One donor's found falls over the 5 h in every run (to 0.55 to 0.68 in
  the last window), most where the 4.5 seed gave its tetrode more units.
- On SD1 itself the two changes add near-noise units on TT2, TT14 and
  TT15, from the 4.5 seed; a shape floor of 0.3 or 0.4 does not remove
  them.

## Results: the template hybrid

`investigations/pipeline-reevaluation/template_hybrid/README.md`,
`results.csv`. The carry bake-off's hybrid plants clean templates (21
units of 5 to 14 MAD in the first 6 h of TTM-003-48H, with sizes that
change over the 6 h), so it errs the other way from the SD1 hybrid's
donor noise. The SD1 variants, scored by the SD1 rule; median found and
false over the 19 units not mixed with a real unit, and how many of the
21 have found at least 0.8 with false at most 0.1:

| Run | found, false | found >= 0.8, false <= 0.1 |
|---|---|---|
| production | 0.971, 0.018 | 10 |
| MountainSort5 4.5, circus-omp | 0.968, 0.020 | 8 |
| MountainSort5 4.5 with seed floor 4.5, circus-omp | 0.972, 0.012 | 10 |
| peel, shape floor 0.5 | 0.953, 0.002 | 12 |
| peel, no shape floor | 0.963, 0.011 | 12 |
| MountainSort5 4.5, peel, no shape floor | 0.954, 0.014 | 11 |
| the same with seed floor 4.5 | 0.958, 0.009 | 13 |

- Production's seed bank has a template within shift-cosine 0.98 of 20
  of the planted units and 0.91 of the last. What production misses is mostly fits under the snr floor on units of 5 to
  6 MAD, more as their size falls. Lowering the snr floor alone frees
  fits that then fail the shape floor; with both floors down found nears
  1 and the median false is about 1.
- Peel lowers false on six of the seven units where production's is over
  0.1, as on the SD1 hybrid, and finds less of the small units and of the
  burst tails; without the shape floor it regains most of that found.
- With circus-omp, removing the shape floor raises false by 0.05 or more
  on 11 units and found by 0.03 or more on six.
- The seed bank's snr floor of 5.0 dropped three planted units that
  MountainSort5 at 4.5 put into clusters of purity 0.91 to 1.00, because
  those clusters had seed snr 4.90 to 4.98. At 5.5, which detects only the
  larger spikes, the same units' clusters had 5.3 to 5.6. With the
  floor at 4.5 no unit is lost. The SD1 hybrid's first 4.5 runs kept
  the floor at 5.0; the floor at 4.5 on SD1 is in the next section.
- Two of the dropped units took over a neighbouring template through the
  0.2 blend. One template went from 64 % of the planted unit's spikes in
  window 0 to nearly all of them by window 4, and had about 10 spikes a
  window after that unit stopped.
- For units of constant size, found moves by a median of 0.013 to 0.030
  over the 12 windows. Where size changes, found follows it in every
  variant.

## Results: the seed floor at 4.5 on SD1

`investigations/pipeline-reevaluation/hybrid/README.md`, "The seed floor
at 4.5", `results_h5_seedfloor.csv`. The 4.5 seed rebuilt with the seed
bank's snr floor at 4.5, on the hybrid of all of SD1 and on SD1 itself.
The held-out donors were scored a second time for these two variants.
Median found and false over the six donors of each split that are not
look-alike pairs:

| Run | dev | held-out |
|---|---|---|
| production | 0.865, 0.149 | 0.697, 0.431 |
| MountainSort5 4.5 with seed floor 4.5, circus-omp | 0.850, 0.139 | 0.747, 0.327 |
| MountainSort5 4.5, peel, no shape floor | 0.908, 0.200 | 0.803, 0.185 |
| the same with seed floor 4.5 | 0.910, 0.218 | 0.804, 0.188 |

- On the hybrid the floor adds one seed unit, of a kind production also
  carries on that tetrode, and with peel moves no donor's found by more
  than 0.016.
- On SD1 itself the 4.5 seed with peel carries 54 units at floor 4.5,
  46 at floor 5.0 and `main` 39. Of the eight added, three are `main`'s
  units that the floor of 5.0 lost (on TT1 and TT16, and a merge on TT10
  undone), three are on TT3 with under 400 spikes each over the 5 h, one
  is a fifth unit on TT2 at 0.3 Hz, and one splits most of `main`'s TT15
  unit 37 in two.
- TT2's three units at 12 to 32 Hz, two of them locked to the 20.07 Hz
  bursts, come with the 4.5 sort at either floor. All three also lock
  to the 100 Hz cycle on the clock (measured 2026-12-07,
  `investigations/pipeline-reevaluation/README.md`).

## Results: laser pulses and a split test

`investigations/pipeline-reevaluation/template_hybrid/README.md`, "Laser
pulses", and `hybrid/README.md`, "A split test on the seed clusters".

- On the template hybrid, three planted units fire in every pulse, the
  first three spikes near full size and the rest at half size. Of the
  half-size spikes (units of 9, 10 and 5 MAD), production with the pulse
  rule finds 0.54, 0.69 and 0.28, and peel without the shape floor 0.22,
  0.31 and 0.17. Peel has
  no fit near 68 to 83 % of them, against 2 to 7 % for circus-omp,
  because it takes no spike under 0.6 of its template, so the pulse rule
  changes nothing for peel. The 4.5 seed with floor 4.5 gives the same
  picture with either matcher.
- Re-clustering each MountainSort5 seed cluster on its own spikes
  (principal components and isosplit6) splits 1 to 4 of 46 to 76
  clusters per seed and never the dev look-alike pair, at any of the
  sample sizes, component counts or isolation settings tried, in the
  production or the 4.5 seed. On the template hybrid it splits one
  planted unit in two.
- The pair's two donors separate at 0.96 with labels only when each spike
  is cut at its own donor's planted time. Cut at MountainSort5's times,
  at the trough or aligned to the cluster's mean, 0.81 to 0.84; isosplit6
  makes one cluster of them every time. Conjecture: telling the pair
  apart needs each spike aligned to its own unit's template, which a
  matcher does and a clustering of one cluster's snippets cannot.

## Results: in-pulse spikes on TTM-003-48H

`investigations/pipeline-reevaluation/README.md`, "Laser pulses on
TTM-003-48H", whose method the session that developed peel reviewed.

- The events measured are circus-omp's fits of each driven unit with a 4
  sd peak nearby, so whether they are the unit's spikes has to be shown.
  By their intervals within a pulse they are one cell's for units 7 and
  16, mostly one cell's for 29, and possibly several cells' for 26, 2005,
  30, 2004 and 28.
- Units 7, 16 and 29 change shape inside the pulses, not only size:
  cosine 0.954 to 0.962 with their spikes outside where synthetic events
  on in-pulse backgrounds reach 0.982 to 0.998, with unequal shrinking
  across wires, while events of the same definition outside the pulses
  keep the outside shape. The change is small in energy (net of the
  synthetic level, about 7 of 203 for unit 7 and 8 of 138 for unit 16). A
  scaled copy of the outside template is not quite an in-pulse template
  for these cells.
- The size of in-pulse events against the accepted spikes (0.58 to 0.81)
  cannot be attributed to the pulse: events of the same definition
  outside are about as small, though they are not shown to be one cell's.
  From 15 ms after onset unit 7's events shrink with time (0.80, 0.72 and
  0.70 of the reference from 15, 50 and 100 ms). The template hybrid's
  "half size, same shape" is not what these cells do; what they do in
  size is not settled.
- Peel with the bank fits 0.05 to 0.58 of the eight units' in-pulse events,
  against 0.29 to 0.82 for circus-omp's accepted fits. Its cost per spike
  stops it more than its amplitude floor.
- With a template of each unit's in-pulse mean from the other windows,
  matched with the bank inside the pulses with the unit's in-pulse rate as
  its expected rate and a theta offset of 10, peel fits 0.38 to 0.96 of
  them, more than circus-omp accepts for every unit. How many of those
  fits are false is not known: left to run between the pulses the
  in-pulse templates add 4 to 19 fits per second that peel with the bank
  does not make, inside the pulses they take over 17 to 50 % of the other
  units' fits, and for unit 16 they add less than twice as much inside
  the pulses as between them, for unit 28 less.
- A hybrid that plants units 7 and 16 on other tetrodes in the same pulses
  shows the direction of the trade for a fast cell, not an operating
  point: for unit 7, at theta offset 10 with in-pulse templates for the
  donor and the hosts' driven units, peel finds 0.81 to 0.91 of the planted
  in-pulse spikes against 0.43 to 0.65 with the bank (0.95 and 0.51 on its
  own tetrode), with 0.7 to 7.3 false fits per second where nothing is
  planted, a floor for a real unit. The hosts' in-pulse templates add 76
  to 162 fits per second that cannot be scored, and without them the
  donor's false fits rise up to ninefold, so a lowered-cost in-pulse
  template must not be added for one unit alone. For unit 16 the hybrid
  is easier than its own tetrode at low cost: peel's own sizes of its
  planted events have nearly the native mean but up to 2.6 times the
  spread, which puts more of them over the bar. For a cell near the bar a
  hybrid's found is not the native one without a native arm to show it.
- Fitting peel's noise inside the pulses (about 8 s a window) instead of
  over the window does not help. Read at equal false rates on the hybrid's
  hosts, found moves by -0.07 to +0.006 (Burg's method for every fit);
  the fit changes the noise's spectrum (template energies 0.68 to 1.30 of
  the window fit's) more than its level (0.90 to 1.05), which acts as a
  change of theta offset. With peelmatch's default estimator such a fit
  fails on 3 of 120 tetrode-windows, and in 0.3.0 a failed fit set a
  wire's level near 0 and made peel take over 500,000 fits in a pass;
  peelmatch 0.4.0 raises instead and offers Burg's method
  (`noise_fit_census.py`, `pulse_hybrid.py --ar-method`).

## Results: circus-omp's selection, admission's residual and retirement

`investigations/pipeline-reevaluation/README.md`, from `omp_gated.py` on,
and `template_hybrid/README.md`, "circus-omp's selection, its floor and
retirement" and "Admission on other residuals". The real-spike hybrid is
the peel design folder's `hybrid_gated` (30 cases of 120 s of 48H-2 with
four foreign units each, as template copies, copies with a real noise
snippet, or real spikes), run by the session that developed peel; the
carry's admission on its output is ours.

- circus-omp selects a template wherever its amplitude estimate is over
  0.25, a constant, whatever the amplitude bounds. The carry's lower
  bound (2.5 sd of the template's matched-filter noise; median 0.46 on
  48H, over 0.25 for 98 % of templates) only sets when it stops and what
  it returns. SpikeInterface's default lower bound, 0.6, is over 0.25 too.
- Most of what it returns is noise: on 60 s chunks of 48H it returns as
  many fits on the traces negated or phase-scrambled as on the native
  traces, template by template, with either selection. Holding the
  selection to the bound ("gated") halves the fits (204 million against
  403 million over 48H's first 24 windows) and takes 0.29 to 0.44 of
  stock's matching time on the two hybrids.
- The carry scores admission on the residual left by every returned fit,
  including the many that fail admission. On the phase surrogate it then
  accepts 12 % (stock) and 6 % (gated) of the native count; scored on the
  residual left by the admitted fits and the fits at or over 4.5 sd by
  their own size (`mf45`), 3 %. On TT9, TT13 and TT14 most of what stock
  accepts and gated does not is of the kind the surrogates also give.
- After admission the two selections score alike: on the real-spike
  hybrid within 0.02 of found at matched false rates, but for up to 0.05
  for stock at the lowest false rates on copies with real noise; on the
  template hybrid on `mf45`, within 0.008 of found unit by unit.
- The residual moves the operating point more than the curve. On the
  template hybrid at the carry's floors `mf45` accepts 17 % fewer spikes,
  finds 0.026 less and has 0.046 less false on average, and 14 units reach
  found 0.8 with false 0.1 against 10. It lowers GT16's in-pulse found as
  the matcher floor at 4.5 did (first three spikes 0.86 to 0.65, without
  the pulse rule). On the real-spike hybrid at matched false rates the two
  residuals cross on copies, and the carry's residual leads by up to 0.03
  on real spikes and by more on copies with real noise. The added
  background in those two conditions may favour a residual that fits
  noise away (conjecture).
- On the carry's residual the shape floor of 0.5 passes about a quarter of
  the phase surrogate's fits that clear the snr floor; on `mf45`, 8 %, and
  0.56 is the 99th percentile.
- Retirement (under 100 accepted spikes in 2 windows; every unit matched
  every 6 windows) with gated selection over 48H's first 24 windows
  leaves out 12 % of the fits and 0.14 % of the accepted spikes. It
  retired TT3's units, two of TT13's and one of TT14's from window 2 and
  10 units the re-seed added in window 12.
- The matcher floor at 4.5 accepts 27 % fewer spikes on 48H and removes
  the in-pulse fits the pulse rule admits, so it is not proposed.

## Where the stages stand

Proposals, not yet signed off, apart from those marked signed off.

- Matcher compute: signed off 2026-12-03, gated selection (the fork's
  `select_within_bounds`, `CarryParams.gated_selection`, planned upstream in
  `2026-12-03_spikeinterface_circus_omp_selection_pr.md`, since
  SpikeInterface's default bound is over 0.25 as well) and retirement
  (`CarryParams.retire_min_accepted` 100, `retire_windows` 2,
  `retire_probe_every` 6), both on by default in `ttm.carry` and off for
  runs recorded before. Signed off 2026-12-04: gated selection checks its
  threshold before picking (fork c8d111d22). Checked after picking, it
  lost 2.0 to 2.7 points of recall on generated Neuropixels data; checked
  before, it takes 5 % more matching time on 48H than checked after, and
  0.10 of the time with neither change. Open: whether admission should score on `mf45` with its
  floors set from the phase surrogate. On these hybrids that is a change
  of operating point, and without the pulse rule it lowers a small driven
  unit's in-pulse found.

- Filter: 300 to 6000 Hz stays, with peel's template ends ramped (signed
  off 2026-11-29). The high-pass band gave no gain on the hybrid for
  either matcher and brings the 7.8 kHz bursts.
- Seed: signed off 2026-12-07, MountainSort5 at 4.5 with the seed
  bank's snr floor at 4.5 (`CarryParams.detect_threshold`,
  `seed_min_snr`; `ttm-sort --detect-threshold 5.5 --seed-min-snr 5.0`
  for runs made before), after the 48H rerun with check before picking
  and retirement (`sortings_carry/t45s45_checkbefore_retire`, 48H's
  `main` since 2026-12-07; `investigations/pipeline-reevaluation/README.md`).
  It is still the weakest stage. No sorter tried separates the dev look-alike
  pair, and the pair is less separable than first measured: 0.82 with
  labels where MountainSort5 cuts its spikes, 0.96 only where each
  donor's own sort placed them. MountainSort5 at 4.5
  helps on live tetrodes and adds noise units on tetrodes without cells,
  so the threshold alone does not settle it. A lower threshold needs a
  seed bank snr floor to match: on the template hybrid the 5.0 floor
  dropped three units that MountainSort5 at 4.5 clustered cleanly. On
  SD1 the floor of 4.5 brings back three of `main`'s units and adds
  three nearly empty ones, and on the SD1 hybrid it changes little. A
  split test on each seed cluster does not split the pair and splits one
  planted unit in two, so it is not proposed; no other seed change has
  evidence for it yet.
- Matcher and admission: on the hybrid, peel without the shape floor, or
  with a floor of 0.3, does best and circus-omp needs its floor of 0.5 to
  hold false down. A planted-cell study on six paired cells of a 32-site
  probe (matcher design notes, planted) found planted and native scores
  agreeing on found but not on false spikes, with a rank correlation of
  0.49 to 0.62 between planted and native D, so a ranking of variants on
  this hybrid by false spikes may not hold for native spikes. The hybrid is biased against the floor (the planted
  noise above). On the template hybrid, which adds no donor noise, the
  floor costs circus-omp little and holds its false down on 11 units,
  and peel without it finds a little more with a little more false. A
  look at the fits the floor rejects on real data is still open. Peel as
  it stands fits 0.05 to 0.58 of the driven units' events inside
  TTM-003-48H's pulses. Proposed: a second matching of each pulse, from
  onset to 5 ms after offset, with an in-pulse template for each
  sustained responder alongside the bank, with its own expected rate and
  a lower theta offset (peel already takes both per template; the theta
  offset as an array is not documented yet). It needs no change to
  peel's kernel and works for any matcher. Its priors need ground truth
  with in-pulse spikes of the real shapes and sizes, the carry needs a
  way to make the in-pulse templates without circus-omp's fits, and an
  in-pulse template is a cell's only where the unit's in-pulse events are
  one cell's. Peel
  also fits its noise on each window's first 60 s, where the carry's own
  noise estimate uses six blocks spread over the window. On TTM-003-48H
  that puts template snr within 10 % of a fit spread over the window for
  90 % of template-windows, but in one window an event in the first
  minute puts it at 0.20 to 0.79 on five tetrodes
  (`peel_noise_windows.py`); a fit spread over the window would avoid
  that. Signed off 2026-11-30: if the carry adopts peel, each tetrode's
  noise fit uses 60 pieces of 1 s spread over the window (`peelmatch`
  0.3.0, `ar_pieces=60`), which on TTM-003-48H matches the spread fit
  above within 0.1 % and puts window 54's snr back at 1.00.
  The default estimator failed on none of 120 such fits on TTM-003-48H's
  pulse windows; Burg's method (peelmatch 0.4.0) cannot fail. Its levels
  are about 10 % lower, but on 60 pieces spread over the window the
  difference lies mostly above 7 kHz, where templates hold little energy:
  on 48 h's pulse windows template energies under the two agree within 1.5
  % for every template but one, and on the pulse hybrid found and false
  fits barely move (`noise_fit_energy.py`). On the 48 h template hybrid,
  also on spread pieces, Burg's spectrum is 2 to 9 % lower between 5 and 7
  kHz on every wire of two tetrodes (up to 7 % on some wires of two
  others), and three large units there have 1.07 to 1.32 times the energy
  under Burg; Burg's model fits held-out noise better on every wire
  tested. On the first minute of a window, as the earlier carries with
  peel fitted, the default can also fit a wire badly without failing: on
  the template hybrid one template had up to 1.76 times its Burg energy
  (`noise_fit_energy_runs.py`). Signed off 2026-12-01: a peel carry fits
  with Burg's method (`ar_method="burg"`, peelmatch 0.4.0), set in the
  carry's own call rather than taken from peelmatch's default, and its
  theta offset is chosen under that fit. The four carries with peel on the
  template hybrid were run again with it (`template_hybrid/README.md`).
  The spread pieces alone, with the default estimator, lower by about half
  the false fits that the bad first-minute fits gave two units (GT20's
  false 0.52 to 0.23, GT4's 0.14 to 0.07); Burg on the same pieces then
  finds 0.076 more of the unit whose template gains energy, with no false,
  and adds 0.02 to 0.06 of false to three units, two of them mixed with
  real units. No unit loses more than 0.008 of found. The 4.5 seed with
  floor 4.5, peel and no shape floor stays ahead, with 14 units at found
  0.8 and false 0.1 against production's 10.
- Periodic signals: signed off 2026-12-07, the analyzer stage flags
  units locked at 0.6 or more to the 100 Hz cycle on the clock or to the
  20.07 Hz bursts (`ttm.periodic`, from the manifest's
  `periodicSignals`), and the viz bundles leave them out. The signals
  stay in the recording. The flagged units are on TT1, TT2 and TT15 in
  every sort and on TT4 in both 48 h recordings, and those on the cycle
  hold 0.17 to 0.32 of each sort's spikes; TT4's other units in
  TTM-003-48H have 0.80 to 0.88 as many spikes within 1.5 ms of the
  burst unit's spikes as at 20 to 40 ms. Subtracting them before sorting
  (`investigations/periodic-signals/`, SD1 and TTM-003-48H's first 6 h)
  removes TT4's burst unit and the units locked to the cycle at 0.70 or
  more on SD1 and 0.88 or more on 48H, and leaves the other tetrodes'
  units' waveforms as they were; units locked to the cycle stay on TT1
  and TT15 (and TT2 on SD1), with 0.084 and 0.12 of the spikes. Since
  2026-12-08 the binary stage subtracts both
  (`ttm.periodic_subtraction`); the sorts above predate it. Signed off
  2026-12-10: the `main` runs of TTM-003-48H, TTM-003-48H-2 and
  TTM-003-SD1 are their sorts of the subtracted binaries. Over TT4 to
  TT12 of TTM-003-48H's whole session it has 7.1 % of the unsubtracted
  sort's unit spikes in none of its units, and a sort of the same
  subtracted binary with dither has 7.3 % of its unit spikes in none of
  the replicate's; TT8 and TT9 change alike in both subtracted sorts.
  Signed off 2026-12-09: a channel or tetrode keeps the signal in a 60 s
  block with fewer than 500 cycles or 50 bursts outside its bad periods
  (66adba1).
- Template update: no measurable effect over 2 h; one donor's decline
  over 5 h is the case to study, with the 48 h hybrid.
- Coincident spikes of two units: in excess on SD1 and the hybrid; a rule
  that keeps the higher-snr spike drops true spikes, so the assignment
  belongs in the matcher.
