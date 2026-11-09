---
title: Circus-omp and wobble, with and without their fixes, in the carry
updated: 2026-11-09
status: needs_verification
---

# Matchers in the carry

The carry (`ttm.carry`, `docs/sorting_pipeline.md` step 5) sorts a long
recording window by window (1800 s each): it matches the current template
bank to the window with a template matcher, admits fits by rules, and
rebuilds each template from the window's admitted spikes before the next
window. It matches with circus-omp, chosen over wobble on comparisons run
from June to October 2026. Two bugs were found in the two SpikeInterface
matchers since, and fixed on the fork `grahamfindlay/spikeinterface`.
- circus-omp could select a template it already held at the same time,
  which cut a matching pass short or gave the fit a very large amplitude
  (`investigations/carry-large-amplitudes/`). The fix, LocOMP (each new
  selection re-fits the nearby selected templates), is 3378ab1 on the
  fork's `circus-omp-duplicate-atoms`; the workspace pins the same change
  cherry-picked onto 0.105.4, 0a15bb81e.
- wobble, with amplitude scaling on (`amplitude_variance` above 0, the
  default), took each detected spike out of its detection objective at unit
  amplitude rather than at its fitted amplitude, and what was left of the
  spike was often detected again as a spike of another unit. The fix is
  e5c4348c2 on the fork's `wobble-consistent-objective`: each new spike is
  fitted together with the spikes it overlaps, and spikes refitted to 0 or
  less are dropped.

Two questions: did the bugs confound the comparisons the choice rested on,
and how do the four matchers compare in the carry as it runs now?

Terms used below. MAD is the median absolute deviation of a wire's noise;
a unit's size is its template's trough in MAD. GTn is ground-truth unit n
of the hybrid, TTn tetrode n. R, P and F1 are recall, precision and their
harmonic mean against the ground truth. snr is a fit's matched-filter
signal-to-noise ratio, and the peeled cosine is the cosine between the
template and the residual with the fit's own spike added back. "Stock" is
SpikeInterface 0.105.4 and "fixed" the same with both fixes. The real
units are the recording's own units, carried alongside the 21
ground-truth units.

## The earlier comparisons

An agent read the earlier comparisons and measured what it could on their
saved outputs, read-only. Its scripts and their printed outputs are in
`audit/`; the arrays they saved were not kept.

Both bugs were active in every comparison: every wobble run had
`amplitude_variance` 1, and every circus-omp run was stock. June's scripts
ran on spikeinterface 0.104.1 (the `gfys_workspace` clone), Track G and the
per-tetrode check on 0.105.2. Neither matcher's code differs from 0.105.4
in anything that changes its output: wobble's peak finder was rewritten in
0.105.1 and gives the same peaks as before on 300 random traces.

The comparisons, all on TTM-001's session 2026-05-27_09-07-52 unless
stated:
1. Head to head, `spike-sorting/` scripts 69 to 72: three 1800 s windows
   at 5, 26 and 40 h, one MountainSort5 bank per window shared by both
   matchers, joint on 64 channels in raw units. Wobble at 0.55 of the
   median template energy, circus-omp with amplitudes from 0.8. Verdict:
   "not a clear win; keep circus-omp".
2. Scripts 73 to 75: wobble dominates on its own frontier and a cosine gate
   of 0.6 brings its refractory violations to 0; circus-omp was kept as the
   simpler primary.
3. Scripts 79 to 85: the gate of 0.60 with wobble's threshold at 0.35 of
   the median template energy was adopted. In script 85, 54 % of the
   spikes a tighter window drops best match a neighbour, which turned the
   work of June 19 toward purity.
4. A full 48 h wobble run (script 58), never scored.
5. Track G (`wobble-fullsize-ttm001/`), windows 55 to 66 of June's carry
   with wobble arms `w35` and `w25` (thresholds 0.35 and 0.25 of the
   window's template bank's median energy, cosine gate 0.60) and `w35a`
   (`w35` with templates re-estimated only from spikes at scale 0.8 or
   more): wobble loses on tight purity (0.855 against 0.884), its bank
   shrinks, and the gate hollows the correlograms.
6. Per tetrode (`wobble-per-tetrode-ttm001/`): wobble does not move between
   joint and per-tetrode matching.
7. TTM-003's optogenetic sessions
   (`subjects/ttm-003/optogenetic_sessions_findings.md`, 8c): wobble at 0.1
   of the median energy finds about an eighth of TT6's in-pulse train.

None of them ran in the carry's setting (per tetrode, whitened, permissive
matching with admission afterwards). The carry bake-off compared
circus-omp only, joint against per tetrode.

What the agent measured:
- Wobble's re-detected remainders (`c_gain.py`, `c_gain_units.py`). At
  Track G's window 55, where every arm starts from the same bank, the
  agent took each pair of spikes of two different units on one tetrode
  within 7 samples in `w35`'s gated output and fitted both members to
  June's preprocessed traces. In 7,346 of the 10,961 pairs the second
  spike would not pass wobble's threshold under the fixed objective: 4.8
  such spikes per 1000 of `w35`'s gated spikes. At window 61 it is 9.3,
  11.3 and 2.0 per 1000 for `w35`, `w25` and `w35a`. All of these second
  spikes pass the cosine gate. June's own head to head saved the same
  footprint: 3.0 to 4.7 % of wobble's spikes, against 1.4 to 2.2 % of
  circus-omp's, were within 0.5 ms of the previous spike on their
  tetrode (`residual_dup_frac`).
- Correlogram centres (`d_ccg.py`): median over same-tetrode pairs of the
  correlogram within 1.5 ms over its 5 to 25 ms flanks, with all lags and
  with lags of 0.25 ms or less left out: gated `w35` 0.353 and 0.188,
  ungated `w35` 0.928 and 0.898, circus-omp 0.612 and 0.708. The agent
  reads the remainders as most of what the gate leaves in the centre.
- Reassignment (`e_reassign.py`, `f_unit_dups.py`): w35 gives 3.2 % of
  circus-omp's spikes to a neighbour at window 55, rising to 20.5 % at
  window 66. The remainders are a median 0.27 % of a unit's spikes (at most
  2.4 %) and do not predict its template's drift (Spearman 0.08).
- circus-omp's cut-short passes (`a_chunk_position.py`, `g_chunk_tet.py`).
  In June's 48 h stage-1 sorting (70.6 M spikes) the fits fall from 1.025
  to 0.977 of the mean across each 1 s chunk; the last tenth over the first
  is 0.953 (0.81 on TT2 to 0.99 on other tetrodes), Track G's circus-omp
  0.957, and all wobble outputs 0.996 to 1.000. At least about 2.4 % of
  circus-omp's spikes were lost.

What that does to each comparison:
- 1: the bugs push its measures both ways. Wobble's remainders raise its
  refractory violations and lower its agreement with MountainSort5 a
  little;
  circus-omp's lost spikes lower its coverage. Conjecture: the bugs neither
  overturn nor confirm "not a clear win".
- 2 and 3: script 73's share of wobble's spikes on a real peak and script
  85's 54 % count the remainders as wobble's spikes or a neighbour's, so
  both are inflated for wobble by an amount not measured (conjecture). The
  gate's effect on refractory violations stands (conjecture).
- 5: the remainders count as impure spikes, so they explain at most 0.5 to
  0.9 points of the 2.9-point purity gap, and the lost circus-omp spikes at
  most a few points of the coverage gap. The bank's shrinkage and the
  gate's hollowing come from the gate, the re-estimation and wobble's
  unit-amplitude detection, which the fix keeps, so the verdict holds
  (conjecture).
- 6: unaffected, since the bug acts within one tetrode (conjecture).
- 7: wobble detects where `2 <x, t> - |t|^2` exceeds its threshold
  (`wobble.py`, the same in both trees), so an isolated spike `a t` needs
  `(2a - 1) |t|^2` above it. At a threshold of 0 or more wobble finds no
  isolated spike under half its template's size; the fix keeps this.

## The bake-off

On the carry bake-off's hybrid ground truth (`investigations/carry-bakeoff/`:
21 known units of 5 to 14 MAD in the first 12 windows of TTM-003-48H, with
bursts at 0.85, 0.7 and 0.6 of full size, size jitter, and three units
answering the laser with a full-size spike and then a train at half size),
the carry bake-off's production candidate, `W_s45_c50_lnb_b2_dt2`, with
the matcher varied. That arm matches each tetrode's four wires on their
own after whitening them, admits a fit with snr 4.5 or more, peeled cosine
0.5 or more and amplitude 0.5 or more of the unit's median fit, removes
the smaller of two fits of one unit within 1.5 ms, admits the driven
units' in-pulse spikes by looser rules, drops fits in the tetrode's bad
periods, and moves each template 0.2 of the way toward the mean of the
window's admitted spikes:
- `omp`: circus-omp with the bake-off's amplitude floor, a fit amplitude
  of at least max(0.2, 2.5 sigma / |t|) times the template, sigma being
  the noise of the template's matched filter.
- `wob`: wobble with a threshold in whitened energy units (`t0`: 0, `t50`:
  50; the starting bank's whitened templates have |t|^2 from 130 to 2,870,
  median 353), `approx_rank` 4 (an exact low-rank template on four wires),
  sub-sample jitter in eighths of a sample, `amplitude_variance` 1,
  refractory 10 frames, every wire visible, fitted scales from 0 up.
  Wobble's output amplitude is the trace at the spike's largest channel in
  both trees, so `_wobble_amp.py` registers `wobble-scaled`, the same
  method with its fitted scale as the amplitude, which admission and the
  rebuild read. Stock wobble with `shared_memory=False` fails in
  `subtract_spike_train` (an index error), so both trees run it with
  `shared_memory=True`.

Each arm ran in one spikeinterface tree put first on `PYTHONPATH`, with
this workspace's environment: `stock` is 0.105.4 (a062c74e9), `fixed` is
0.105.4 with 0a15bb81e and e5c4348c2 cherry-picked (438284050, the local
branch `matching-fixes-0.105.4`, not pushed). `matcher.json` in each arm's
directory records the tree, the reference and the matcher settings.
- `A_` arms keep the starting templates (blend 0), windows 0 and 1 (stage
  A).
- `C_` arms carry the templates per tetrode over windows 0 to 11.
- `J_` arms carry them jointly with the bad periods masked, circus-omp
  only (the bake-off's `W_joint_masked_s45_c50_lnb_b2`). A cut-short pass
  in a joint run ends the pass on all 16 tetrodes.

The tables name each arm by matcher, tree and, for the carries, per
tetrode or joint. Small units are those of 6 MAD or less (10 of the 21),
large the others; match min is the minutes of matching per window.

The arms ran on two hybrids: the bake-off's `v2` (global median, the
original seed bank), and `v2_aligned_seed` (the aligned median of
`ttm.reference` and the seed bank re-sorted on it, as production runs now).
The bake-off's own arms on `v2` were run before the bad periods were
detected again on 2026-11-03; they are scored in
`results/reference_*.csv` for comparison only.

Code:
- `run_matchers.py`: the arms, on `_bake.py`'s carry loop.
- `_wobble_amp.py`: `wobble-scaled`.
- `score_matchers.py`: `score.py`'s scoring per arm and window, pooled
  over the small (6 MAD or less) and large units as in
  `compare_carries.py`, plus close pairs of a found ground-truth spike and
  another unit's spike within 7 samples (less the same 3 ms later), fits
  in the last tenth of each 1 s chunk over the first tenth, the refractory
  rule's removals over accepted fits per real unit, and the matching
  minutes per window from the arm's log (the server was shared, so they
  are not benchmarks).
- `compare_admitted.py`: ground-truth recall by spike size and class for
  two arms, and the real units' accepted spikes split by whether the other
  arm accepted them on the same unit, on another unit of the tetrode, or
  not at all.
- `where_lost.py`: for the stage A arms, whether a ground-truth spike was
  lost at matching or at admission, and to which rule.
- `time_event.py`: matching time inside and outside the multi-tetrode
  event of window 1.
- `fixed_extra.py`: for two arms, the ground-truth units' accepted fits
  that are within 10 samples of one of their unit's ground-truth spikes
  (true) and those that are not (false), per unit, and both kinds by the
  interval to the nearest other accepted fit of the same unit.
- `fixed_only.py`: for two arms, the ground-truth units' accepted fits
  that one arm has and the other lacks, with the share that is true, the
  other arm's decision there, the fits' stored scores, the interval to
  the nearest shared fit of the unit, and whether the arm accepted another
  unit's fit within 0.5 ms, as
  `investigations/carry-large-amplitudes/extra_fits.py` measures them on
  TTM-003-48H-2. The committed CSVs come from `BAKE_REFERENCE=aligned_seed`
  with the default arms; `results/fixed_only_bins_aligned_seed.csv` splits
  the fixed-only fits by snr and peeled cosine.
- `wobble_slow/`, where fixed wobble's time goes in the event ("Matching
  time"). `harness.py` times wobble per tetrode and per internal function
  on 1 s chunks of `v2` with the starting bank, and saves the spikes.
  `pipeline_time.py` reruns `time_event.py`'s wobble timing.
  `agreement.py` compares harness outputs with fixed wobble's
  (`compare_out.py` is an earlier version). `repro_dense.py` reproduces
  the slowdown on synthetic data. `count_*.diff` and `patched_*.diff` are
  the counting and cached-product changes to the fixed tree.

Bulk output is under
`/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/{v2,v2_aligned_seed}/matchers/`.

## Stage A: the starting templates

Windows 0 and 1 of `v2` with the starting templates kept, means over the
two windows (`results/stageA_summary.csv`). Half-size laser, burst tail
and event are the large units' recall of their half-size in-pulse train,
of the smaller spikes of a burst, and in the multi-tetrode event of window
1 (2287 to 2696 s). Chunk tail is the fits in the last tenth of each 1 s
chunk over those in the first.

| arm | small R / P | small F1 | large R / P | large F1 | half-size laser | burst tail | event | chunk tail | match min |
|---|---|---|---|---|---|---|---|---|---|
| circus-omp, stock | 0.746 / 0.894 | 0.811 | 0.916 / 0.913 | 0.914 | 0.662 | 0.860 | 0.902 | 0.987 | 6.7 |
| circus-omp, fixed | 0.748 / 0.883 | 0.808 | 0.918 / 0.907 | 0.912 | 0.663 | 0.862 | 0.903 | 1.000 | 15.2 |
| wobble t0, stock | 0.650 / 0.924 | 0.760 | 0.844 / 0.940 | 0.890 | 0.461 | 0.771 | 0.691 | 1.001 | 1.2 |
| wobble t0, fixed | 0.721 / 0.913 | 0.803 | 0.906 / 0.932 | 0.918 | 0.545 | 0.838 | 0.890 | 1.001 | 25.8 |
| wobble t50, stock | 0.643 / 0.940 | 0.760 | 0.841 / 0.949 | 0.892 | 0.380 | 0.766 | 0.682 | 1.001 | 1.1 |
| wobble t50, fixed | 0.709 / 0.932 | 0.802 | 0.901 / 0.941 | 0.920 | 0.439 | 0.832 | 0.880 | 1.002 | 20.5 |

The threshold of 50 trades recall for precision at about the same F1 and
finds fewer half-size in-pulse spikes, so the carries use 0. In no arm is
an accepted spike of another unit within 7 samples of a found ground-truth
spike more common than at a 3 ms offset (`other_near_gt` -0.004 to
-0.001): no remainder of a ground-truth spike is accepted as another
unit's spike in measurable numbers, stock or fixed.

Where the spikes are lost (`where_lost.py`, `results/where_lost.txt`): in
window 0 stock and fixed wobble fit 98.2 and 98.4 % of the ground-truth
spikes on their own unit, as circus-omp does (98.8 and 98.9 %), and
accept 80.0 and 87.6 % (circus-omp 89.6 and 89.8 %). Stock wobble's
fitted scale puts 16,623 of them under the relative floor, fixed wobble's
70; the shape rule rejects 12,988 against 9,981. Stock wobble does not
output that scale (its amplitude is the trace), so this part of its loss
comes from the carry reading the scale, not from detection.

## Carries on the global-median hybrid

Means over the 12 windows of `v2` (`results/carries_summary.csv`).
Refractory p90 is the 90th percentile, over the real units' windows with
200 accepted fits or more, of the fits the refractory rule removed over the
accepted fits.

| arm | small R / P | small F1 | large R / P | large F1 | half-size laser | burst tail | event | chunk tail | refractory p90 | match min |
|---|---|---|---|---|---|---|---|---|---|---|
| circus-omp per tetrode, stock | 0.723 / 0.866 | 0.787 | 0.931 / 0.896 | 0.913 | 0.610 | 0.933 | 0.903 | 0.983 | 0.302 | 6.6 |
| circus-omp per tetrode, fixed | 0.727 / 0.860 | 0.787 | 0.933 / 0.887 | 0.909 | 0.610 | 0.936 | 0.903 | 1.001 | 0.377 | 7.3 |
| wobble t0 per tetrode, stock | 0.629 / 0.840 | 0.718 | 0.850 / 0.938 | 0.892 | 0.424 | 0.833 | 0.696 | 1.001 | 0.079 | 1.1 |
| wobble t0 per tetrode, fixed | 0.691 / 0.859 | 0.765 | 0.912 / 0.928 | 0.920 | 0.490 | 0.892 | 0.884 | 1.001 | 0.264 | 5.5 |
| circus-omp joint masked, stock | 0.679 / 0.935 | 0.784 | 0.908 / 0.937 | 0.922 | 0.510 | 0.899 | 0.884 | 0.922 | 0.098 | 2.8 |
| circus-omp joint masked, fixed | 0.702 / 0.915 | 0.793 | 0.923 / 0.921 | 0.922 | 0.548 | 0.924 | 0.897 | 1.001 | 0.241 | 2.9 |

The bake-off's own arms on the same hybrid, run before the bad periods were
detected again (`results/reference_summary.csv`), have small and large F1
0.785 and 0.911 per tetrode and 0.779 and 0.920 joint.

Ground-truth recall by size and class, pooled over units and windows
(`compare_admitted.py`, `results/admitted_*`); size is the spike's size
factor relative to its unit's size in that window:

| size factor | spikes | circus-omp stock | circus-omp fixed | wobble stock | wobble fixed |
|---|---|---|---|---|---|
| under 0.4 | 1,037 | 0.136 | 0.138 | 0.060 | 0.067 |
| 0.4 to 0.5 | 6,798 | 0.358 | 0.360 | 0.206 | 0.250 |
| 0.5 to 0.55 | 12,391 | 0.418 | 0.423 | 0.270 | 0.340 |
| 0.55 to 0.6 | 35,899 | 0.466 | 0.471 | 0.325 | 0.401 |
| 0.6 to 0.7 | 120,216 | 0.568 | 0.572 | 0.445 | 0.518 |
| 0.7 to 0.8 | 131,370 | 0.669 | 0.674 | 0.566 | 0.633 |
| 0.8 to 0.9 | 340,618 | 0.762 | 0.766 | 0.670 | 0.733 |
| 0.9 to 1.1 | 2,182,904 | 0.843 | 0.846 | 0.759 | 0.819 |
| 1.1 or more | 200,040 | 0.894 | 0.897 | 0.816 | 0.874 |

| class | spikes | circus-omp stock | circus-omp fixed | wobble stock | wobble fixed |
|---|---|---|---|---|---|
| isolated | 2,285,647 | 0.842 | 0.846 | 0.759 | 0.819 |
| burst lead | 245,575 | 0.836 | 0.840 | 0.745 | 0.811 |
| burst tail | 485,096 | 0.659 | 0.664 | 0.551 | 0.620 |
| first in pulse | 1,528 | 0.925 | 0.931 | 0.773 | 0.869 |
| half-size in pulse | 13,427 | 0.489 | 0.493 | 0.313 | 0.376 |

At size factors of 0.5 or more, 2.9 to 9.1 % of the ground-truth spikes
in a size bin are found by fixed circus-omp and not by fixed wobble, and
0.5 to 0.8 % by fixed wobble alone; below 0.5, 7.3 and 11.4 % against 0.2
and 0.4 %.

On the real units, of fixed circus-omp's accepted spikes, 71.9 % are
accepted on the same unit by fixed wobble, 5.4 % on another unit of the
tetrode and 22.8 % not at all; of fixed wobble's, 85.5, 5.7 and 8.8 %.
Spikes only one matcher accepts are weaker than shared ones (snr 5.4 and
5.9, peeled cosine 0.57 and 0.56, against 7.1 and 7.0, 0.69 and 0.66). Of
fixed circus-omp's real spikes, 7.2 % are not accepted by stock circus-omp
at all, and of stock's, 4.2 % are not accepted by fixed; both groups have
a median snr of 5.3 and peeled cosine of 0.56.

Small-unit precision by window: fixed wobble starts above stock circus-omp
(0.942 against 0.932 in window 0) and ends below it (0.785 against 0.858
in window 11; fixed circus-omp 0.926 and 0.854). Most of that late loss is
GT20 on TT8 and GT0 on TT1 (6 and 5 MAD): by windows 9 to 11 their
templates are about 1.5 times their true size in stock circus-omp and in
both wobble arms, and their precision there is 0.055 and 0.42 for fixed
wobble, 0.21 and 0.55 for stock circus-omp. In the bake-off the aligned
reference raised per-tetrode small-unit precision from 0.866 to 0.909, so
the two fixed matchers were run there too.

The circus-omp fix changes little per tetrode, where a cut-short pass
ends one tetrode's chunk, but in the joint run a cut-short pass ends all
16 tetrodes' chunk: there stock's last tenth of each chunk has 7.8 %
fewer accepted fits than its first, and the fix raises small-unit recall
by 2.3 points, half-size in-pulse recall by 3.8 and burst-tail recall by
2.5.

## Carries on the aligned, re-seeded hybrid

Means over the 12 windows of `v2_aligned_seed`. The table holds the two
fixed matchers (`results/aligned_summary.csv`) and stock circus-omp per
tetrode with the bad periods the fixed arms used
(`results/aligned_omp_summary.csv`). It also holds the bake-off's own
per-tetrode and joint arms there, which ran stock circus-omp before the
bad periods were detected again (`results/aligned_reference_summary.csv`):

| arm | small R / P | small F1 | large R / P | large F1 | half-size laser | burst tail | event | chunk tail | refractory p90 | match min |
|---|---|---|---|---|---|---|---|---|---|---|
| circus-omp per tetrode, fixed | 0.738 / 0.900 | 0.810 | 0.935 / 0.897 | 0.916 | 0.634 | 0.937 | 0.906 | 1.000 | 0.149 | 7.5 |
| wobble t0 per tetrode, fixed | 0.697 / 0.882 | 0.778 | 0.914 / 0.931 | 0.922 | 0.526 | 0.887 | 0.890 | 1.001 | 0.070 | 5.5 |
| circus-omp per tetrode, stock | 0.735 / 0.909 | 0.812 | 0.933 / 0.905 | 0.918 | 0.634 | 0.935 | 0.905 | 0.985 | 0.112 | 6.5 |
| circus-omp per tetrode, stock (bake-off) | 0.732 / 0.909 | 0.809 | 0.929 / 0.905 | 0.917 | 0.634 | 0.927 | 0.905 | 0.985 | 0.114 | |
| circus-omp joint masked, stock (bake-off) | 0.681 / 0.953 | 0.792 | 0.903 / 0.941 | 0.921 | 0.570 | 0.880 | 0.892 | 0.904 | 0.075 | |

Head to head (`results/admitted_C_omp_fixed_vs_C_wob_fixed_t0_aligned_seed_*`):
at size factors of 0.5 or more, 2.8 to 9.1 % of the ground-truth spikes in
a size bin are found by fixed circus-omp alone and 0.5 to 0.8 % by fixed
wobble alone; below 0.5, 8.4 and 11.1 % against 0.2 and 0.3 %. Pooled
over units, half-size in-pulse recall is 0.510 against 0.399. Of fixed
circus-omp's accepted spikes on the real units, 72.8 % are accepted on the
same unit by fixed wobble, 6.2 % on another unit of the tetrode and 21.0 %
not at all; of fixed wobble's, 86.7, 7.0 and 6.4 %.

Small-unit precision by window goes from 0.960 to 0.793 for fixed wobble
and from 0.954 to 0.871 for fixed circus-omp. By windows 9 to 11 both
arms' templates for GT20 on TT8 are 1.49 times its true size; wobble's
unit holds 17,036 spikes per window at precision 0.045, circus-omp's
6,542 at 0.156. On GT12, mixed with a TT4 unit, precision is 0.515
against 0.615. On the other small units wobble's precision is the same or
higher (GT4 on TT9 0.962 against 0.846).

Window 1 took fixed wobble 53.1 min of matching here and fixed circus-omp
25.9 min, about as long as on `v2`.

## What the circus-omp fix adds per tetrode

Per tetrode, the fix changes F1 by 0.4 points or less on both hybrids.
On `v2_aligned_seed` it gains 0.3 and 0.2 points of small- and
large-unit recall and loses 0.9 and 0.8 points of precision, and the real
units' accepted fits rise 3.1 %. `fixed_extra.py` splits the ground-truth
units' accepted fits over the 12 windows into true fits, within 10
samples of one of their unit's ground-truth spikes, and false fits, the
others (`results/fixed_extra_units*.csv`,
`results/fixed_extra_interval*.csv`):

| hybrid | true, stock | false, stock | true added by the fix, net | false added, net |
|---|---|---|---|---|
| `v2` | 2,458,401 | 327,332 | 11,421 | 27,151 |
| `v2_aligned_seed` | 2,482,674 | 249,016 | 8,595 | 25,853 |

- On `v2` and `v2_aligned_seed`, 70 and 75 % of the ground-truth units'
  net added fits are false.
- On `v2_aligned_seed`, six units gain over 1,000 false fits each
  (1,109 to 7,150; 23,760 in all, 92 % of the net). Before the fix, 56 to
  91 % of those units' accepted fits were true. They include GT20 on TT8
  and GT12, the two units the previous section names for low precision.
  On `v2`, eight units gain over 1,000 each and one loses 2,124.
- The interval used below runs from each accepted fit to the nearest
  other accepted fit of the same unit. The refractory rule leaves none
  under 1.5 ms. Measured that way, the fix adds proportionally more false
  fits at short intervals. On `v2_aligned_seed`, in the bins starting at
  1.5, 2, 3, 5, 10, 30 and 100 ms, the false fits rise by 19, 19, 17, 17,
  12, 9 and 4.5 % and the true fits by 8.9, 1.6, 0.7, 0.7, 0.6, 0.4 and
  -0.6 %. In absolute numbers most added false fits are still far from
  another fit of their unit: 68 % at 10 ms or more, 9 % under 3 ms. On
  `v2` the false fits rise by 23, 21, 19, 16, 9, 4 and 1.4 %.
- The fits only one arm accepts are mostly false in both directions
  (`fixed_only.py`, `results/fixed_only_aligned_seed.csv`). On
  `v2_aligned_seed`, 25.1 % of the 76,610 fixed-only fits of the
  ground-truth units are true and 25.2 % of the 42,162 stock-only fits,
  against 91.9 % of shared fits. The fixed-only fits have a median
  amplitude of 0.82 of their unit's median, snr 5.2 and peeled cosine
  0.53. At 44 % of them stock rejected a fit of the same unit on the snr
  or relative floor, and at 39 % on the peeled cosine (the shape rule)
  (`results/fixed_only_status_aligned_seed.csv`).

## Matching time

Window 1 holds the multi-tetrode event (2287 to 2696 s), a bad period the
per-tetrode carry drops after matching. On `v2` fixed wobble took 52.5 min
to match window 1 against 1.0 to 1.7 min for each other window, fixed
circus-omp 25.8 against 4.1 to 8.3, stock wobble 1.5 and stock circus-omp
7.9. On 20 s stretches with the starting bank (`time_event.py`,
`results/time_event.txt`; a shared server, one run each):

| matcher | outside the event (1900 to 1920 s) | inside (2400 to 2420 s) |
|---|---|---|
| wobble, stock | 27,067 fits, 3.6 s | 399,569 fits, 13.2 s |
| wobble, fixed | 25,507 fits, 4.7 s | 405,850 fits, 258.1 s |
| circus-omp, stock | 123,619 fits, 9.7 s | 311,260 fits, 34.6 s |
| circus-omp, fixed | 124,671 fits, 8.2 s | 1,129,138 fits, 113.7 s |

Inside the event fixed wobble takes 19 times stock wobble's time per fit
(636 against 33 us), outside 1.4 times. Fixed circus-omp makes 3.6 times
stock circus-omp's fits there at about the same time per fit. The joint
arms match with the bad periods masked and do not pay this.

`wobble_slow/` measures where fixed wobble's time goes, with logs in
`wobble_slow/results/`. The runs used `v2` with the starting bank, under
nice 10 on the shared server, one run each.
- `harness.py`, `run1_*.txt`: on the 1 s chunk at 2400 s, all 16
  tetrodes in one process, stock takes 1.74 s and fixed 138 s, with about
  the same number of main-loop iterations (312 and 304). Of fixed's time,
  136.8 s is in `_wobble_numba.add_spikes`.
- Nearly all of it is on the seven tetrodes the event covers, TT1 to TT4
  and TT14 to TT16. The worst, TT4, gives 5,748 spikes in 87.7 s against
  0.46 s.
- After placing a new spike, `add_spikes` takes out and places again every
  spike its template overlaps (within 90 samples), and queues all of them
  again whenever one moves. Re-placements are capped at 10 per spike
  involved (`_JointFit.max_replacements`).
- `count_*.diff`, `run_count_*.txt`: instrumented counts on TT4.
  - A new spike overlaps 17 spikes on average when placed, and costs 44
    placements, its own included.
  - Each placement solves for 25 overlapping spikes on average (at most
    48).
  - The cap is reached for 2 of the 5,750 spikes placed.
- A log-log fit of time against spike count over the seven tetrodes gives
  an exponent of about 2.7 for fixed and 1.0 for stock.
- `run3_*.txt`, `agreement.txt`: `harness.py` set the cap to 0 and to 1 at
  run time.
  - At 0 the chunk takes 2.0 s, so re-placement is 98.5 % of fixed's time
    there.
  - The total count stays within 1 % of fixed's (21,543 and 21,637
    against 21,702).
  - But only 86.6 % of fixed's spikes have a spike of the same unit within
    3 samples at a cap of 0, and 95.3 % at a cap of 1, which takes 20.2 s.
    Stock's figure is 68.0 %.
- `patched_*.diff`, `run2_*.txt`, `pipe.txt`, `agreement.txt`: the fix
  computes each inner product of two templates from their waveforms every
  time it needs one. In a scratch copy of the fixed tree, these products
  were read instead from a table built once per matcher.
  - The output is the same in every field: all 16 tetrodes of the chunk,
    and both 20 s stretches.
  - The chunk takes 52 s instead of 134 s.
  - `pipeline_time.py` reran `time_event.py`'s wobble timing under these
    conditions. Over the 20 s inside the event, stock takes 5.5 s, fixed
    232 s and the patched tree 92 s; outside it the three take 3.9 to
    4.2 s.
  - Those times differ from `time_event.txt`'s. On this rerun, fixed
    wobble's time per fit inside the event is about 41 times stock's,
    not 19.
- `repro_dense.py`, `repro_*.txt`: the same on synthetic data, no
  recording needed. It uses 5 templates on 4 channels, 1 s of white noise
  with a band-limited burst added, one thread per library. At a burst RMS
  of 12 times the noise, stock gives 3,788 spikes in 0.24 s, fixed 4,339
  in 50.9 s and the patched tree 4,339 in 20.2 s. Without the burst, none
  finds a spike.
- These results were sent to the session that wrote e5c4348c2, on
  2026-11-09.

## What this suggests

The analyst's reading, not yet confirmed by the user.
- Both bugs were active in every earlier comparison. By the audit's
  account the verdicts against wobble (June's "not a clear win", Track G)
  stand, with June's purity measures inflated for wobble by an unmeasured
  amount, but none of the comparisons ran in the carry's setting. There
  the wobble bug was costly: on `v2` the fix raises wobble's small-unit F1
  from 0.718 to 0.765 and large from 0.892 to 0.920, and its recall by
  4.4 to 7.6 points at every size factor of 0.4 or more and by 6.0 to 9.6
  in every class. Part of stock wobble's loss comes from the carry
  reading its fitted scale.
- With both matchers fixed, on the aligned reference and per tetrode as
  production runs, circus-omp has the higher small-unit F1 (0.810
  against 0.778) and finds more of the large units' half-size in-pulse
  trains (0.634 against 0.526) and burst tails (0.937 against 0.887);
  wobble has more large-unit precision (0.931 against 0.897; F1 0.922
  against 0.916) and fewer refractory conflicts. The loss of the
  half-size trains is what wobble's detection rule leads one to expect,
  and the fix keeps that rule.
  These results give no reason to replace circus-omp in the carry.
- The circus-omp fix matters more for joint matching than per tetrode:
  on `v2` it raises joint small-unit recall by 2.3 points and half-size
  in-pulse recall by 3.8. Per tetrode it removes the loss of fits toward
  the chunks' ends. But most of the ground-truth units' added fits are
  false, 92 % of them on six units whose fits were already 56 to 91 %
  true, so F1 is unchanged or slightly lower. What it adds per tetrode is
  mostly more of what the matcher already gets wrong, rather than spikes
  it missed.
- Fixed wobble is slow in dense artifact stretches because each new
  spike re-places the spikes it overlaps. The cost grows much faster than
  linearly with the number of spikes on the tetrode ("Matching time").
  Caching template products saves about 60 % of the time with the same
  output, leaving it about 17 times stock's. The fix's commit
  (e5c4348c2) reports about the same speed as stock; outside the event
  that holds here (4.0 s per 20 s against stock's 3.9 s).

Not run: Track G's first stage again under the fixed matchers, which the
agent suggested only for the record, and June's comparisons 1 to 3, whose
measures were judged inadequate on June 19 and whose setting no longer
exists.
