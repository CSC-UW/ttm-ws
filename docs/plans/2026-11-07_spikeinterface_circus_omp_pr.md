---
title: A spikeinterface issue and PR for circus-omp selecting atoms it already holds
updated: 2026-11-09
---

# spikeinterface: circus-omp selects atoms it already holds

Not filed. A bug. On 2026-11-08 a fix (LocOMP) was committed on my fork as
3378ab1 (branch `circus-omp-duplicate-atoms`, on upstream `main`), and
ttm-ws pins its backport onto 0.105.4 (branch
`circus-omp-duplicate-atoms-0.105.4`, commit 0a15bb81). Open an issue,
since the choice between fixes needs the maintainers, together with a PR
for the smallest fix, and push or open nothing without my go-ahead. Check
spikeinterface's current `main` first and search its issues again. On
2026-11-07 upstream `main` (commit 7be675c89) had the same
`CircusOMPPeeler` as 0.105.4, which ttm-ws pinned then, and a search of the
issues found none about this. The measurements are in
`investigations/carry-large-amplitudes/`; read its README first. Pass
numbers below count from 0, as in the investigation.

## The bug

`CircusOMPPeeler.compute_matching` (`sortingcomponents/matching/circus.py`,
method "circus-omp") works on a grid of atoms, one per template and sample,
and keeps one amplitude per atom in `final_amplitudes`, in units of the
template. Each pass of its `while` loop finds peaks of the scalar products.
For each peak it adds a row for the best atom there to a triangular factor
`M` and solves with `potrs` for the amplitudes of the selected atoms near
it, less than `self.vicinity` samples away. `self.vicinity` is the
`vicinity` argument (default 2) times the template length, 180 samples for
TTM-003's 90-sample templates. It then subtracts each changed amplitude's
difference, times the atom's overlaps, from the scalar products. Nothing
stops it from selecting an atom it has already selected; I call each
selection of an atom a copy of it.

The investigation replayed two chunks, cases A and B, each 1 s of one
tetrode of TTM-003. In them:

- A copy's overlaps with the atoms near it are those of the atom it
  copies, so its pivot `Lkk = 1 - ||row||²` comes out near zero: 2.4e-7
  and 3.6e-7, two and three times float32's machine epsilon. The check
  meant to stop dependent atoms, `if Lkk <= omp_tol` with `omp_tol` that
  epsilon, let them through.
- A later solve that included the copies gave them huge amplitudes of both
  signs. In case A three copies got -1,463,420, 933,179 and 530,242, which
  sum to 1.0; over the 23 solves before, the atom's amplitude summed over
  its copies was 0.82 to 1.41. In case B four copies of another atom got
  amplitudes that sum to about 0.
- `final_amplitudes[sub_selection[0], sub_selection[1]] = new_amplitudes`
  writes all copies of an atom to its one cell. numpy does not guarantee
  which write to a repeated index is kept; in the replays it was the last.
  In both blow-ups the last copy's value was huge and positive, and the
  default `amplitudes=[0.6, np.inf]` has no upper bound to drop it. The
  cell can also lose a spike: in case A, after the copy of pass 15, it held
  0.16 while the two copies summed to 1.36.
- In case B the same solve gave an atom 274 samples from the copies
  4,449,540, although the templates are 90 samples long and the two do not
  overlap.

Skipping atoms already selected removed the large amplitudes in both
chunks (item 1 below). That the copies cause them there is my reading, as
in the investigation's "Reading", which files it as conjecture.

How an atom comes to be selected again is my reading of the code, not
measured:

- The residual update computes each copy's difference against the shared
  cell, so a solve subtracts the sum of the copies' amplitudes minus the
  number of copies times the cell's old value. When an atom with one copy
  gets a second, the residual keeps the atom at the cell's old value. In
  case A the second copy (pass 15) was added when the cell held 0.82; the
  two copies then held 1.36, of which 0.54 had been subtracted, so 0.82 of
  the atom stayed in the residual. The third copy came in the next pass.
  For a third copy the arithmetic differs: after it, case A's residual
  held -0.05 of the atom, not the cell's old value of 0.16. An atom can be
  selected again when its amplitude in the residual (the scalar product
  over its norm) is over 0.25, it is the best template at its sample, and
  its sample is a local maximum of the pass's maximum filter.
- Case A's atom was first selected in pass 2, so its second copy, in pass
  15, needs another cause. Each row of `M` has entries for the atoms near
  its atom when that atom was selected. A solve takes the block of `M` for
  the atoms near the new one and drops those rows' entries for atoms
  outside that set, so the block is not a factor of the set's Gram matrix.
  The solve also leaves out selected atoms farther away that overlap atoms
  in the set. So a solve need not leave the residual orthogonal to the
  selected atoms. In case A the solves after selections 727, 729 and 730
  (column `order` of `results/replay_omp_history.csv`, from 0) gave the
  atom a total of 1.36, and the one after selection 728 (pass 14, 21
  atoms) gave 0.82, which puts about 0.54 of it back in the residual. The
  same dropped entries would explain how case B's error reached an atom
  that does not overlap the copies.
- A second fault on the same path: a row of `M` is written only at the
  overlapping atoms before the triangular solve, which reads the whole
  vicinity, and the other entries are zero only because each row is used
  once. After the pivot check's `break`, the next selection reuses the row,
  with the rejected atom's values left in the entries it does not
  overwrite. Whether this happened in the replays was not checked.

The `engine` option changes only how the scalar products are computed; the
selection loop is shared, so the numpy and torch engines both have it. The
replays used numpy. The `vicinity=0` branch, which solves over all
selections, was not tested. spykingcircus2 uses circus-omp by default;
whether its sorts show large amplitudes was not checked.

On TTM-003's two 48 h recordings, 30,541 and 22,279 fits that the carry
did not mark as inside a bad interval have amplitudes over 10 times the
median of their unit's accepted fits in the window, and every one of the
96 windows of each recording has some. The carry marks only fits above its
snr floor as inside a bad interval (reason code 5), so these counts also
hold fits inside bad intervals that fell below that floor. Whether all of
them come from copies was checked only in the two chunks. The carry
rebuilds templates from its fits. There were five changes over 0.3 of a
template's norm between windows, the only size checked, and for each a
replay of that window's update with the large fits set to their unit's
median kept the norm within 1 % of its value before. One of the five
templates became 53 times too large, and its unit has no accepted fits in
the last 29 h of the recording. I read this as harm done by the large
amplitudes (the investigation's "Reading" files it as conjecture). The
reproduction has to be synthetic; whether to share a chunk of TTM-003 is
my decision.

## What the PR could do

1. Never select an atom twice. Keep a boolean grid of selected atoms, set
   only once an atom passes the pivot check, and when the best atom at a
   peak is already selected, skip it and mask its scalar product before
   the next pass's argmax and maximum filter. Without the mask it stays
   the peak and suppresses its neighbourhood in every pass.
   `replay_omp.py` did this on the two chunks by setting its scalar product
   to minus infinity (`results/replay_omp_skip.csv`):
   - the largest output amplitude fell from 530,242 and 4,449,540 to 3.43
     and 1.83, and the two large fits' atoms got 1.40 and 0.89;
   - the outputs gained 11 and 26 fits, 23 and 68 fits were in one output
     only, and of the fits in both with a stock amplitude of 10 or less,
     27 of 274 and 65 of 554 changed amplitude by over 0.05.

   A skipped atom's amplitude still changes in later solves that include
   it, but what is left of its scalar product is never matched again. Minus
   infinity breaks the `relative_error` stop: `np.linalg.norm` of the
   scalar products becomes infinite, the ratio of two norms NaN, and the
   loop ends (the `ignore_inds` path avoids this with its `not_ignored`
   mask). The replays ran only the `max_failures` stop. So exclude selected
   atoms in a way all three stop criteria handle, and test all three. Zero
   the row of `M` whenever an atom is not added, which also fixes the stale
   row after `break`.
2. Alternatives to put to the maintainers in the issue, all untested:
   - when the best atom is already selected, re-solve the amplitudes of
     the atoms near it without adding a row;
   - solve each set of nearby atoms with a factor of that set's own Gram
     matrix (the solved sets held 25 and 37 atoms in the two blow-ups), at
     a cost to measure. With a copy in the set that matrix is singular, so
     this still needs item 1 or a dependence check;
   - at a dependent pivot, skip the atom instead of `break`, with a
     tolerance that allows for float32 rounding of the row's norm. As the
     code stands, `break` leaves the loop over the pass's peaks and skips
     the rest of them, so a larger `omp_tol` alone would make an atom that
     stays a peak cut short every pass; with the default `max_failures`
     stop, matching ends after five consecutive passes in which the number
     of atoms within the amplitude bounds does not rise.

   The issue should also ask whether leaving out overlapping atoms beyond
   the vicinity is an intended approximation.
3. Whatever the fix, check that no other near-dependent selection, such as
   one template at two adjacent samples or two near-identical templates,
   still produces large amplitudes.

## The test

`sortingcomponents/matching/tests/test_template_matching.py` only checks
that each method runs, and `benchmark/tests/test_benchmark_matching.py` is
skipped and out of date (it names a method "circus-omp-svd" that is not in
`matching_methods`). Add a circus-omp case on synthetic traces on which
`main` gives a huge amplitude, if such traces can be built; nobody has
tried. A guess at where to start, resting on the reading above:
`generate_ground_truth_recording` with few channels, many units with
similar templates and high rates, so that overlapping spikes chain over
more than the vicinity.

To find copies while searching, use an instrumented copy of the loop like
`omp_trace` in `investigations/carry-large-amplitudes/replay_omp.py`. It
copies 0.105.4's numpy path, which equals `main`'s, and records every
selection with its pivot. It needs `engine="numpy"`, `amplitudes` as an
array of shape (templates, 2), `shared_memory=True`, no `ignore_inds`, the
`max_failures` stop and `vicinity` above 0, and it takes a `watch` atom
(template, sample) whose amplitudes it records after each solve; pass
(0, 0) when no atom is of interest, as its skip run does.

The test runs only the fixed code: assert that no output amplitude exceeds
a bound such as 10, and show once by hand, in the PR body, that `main`
exceeds it on the same traces. If no synthetic case turns up, report that
before writing the PR.

Also compare stock and fixed head to head on generated ground truth with
`MatchingStudy` (`benchmark/benchmark_matching.py`): recall and precision
per unit (`get_performance_by_unit`) and run time (`get_run_times`), for
both engines and all three stop criteria. The branch replaces the stock
code, so for one study register a copy of the stock class under another
name in the benchmark script, or run the study once on each branch. Each
case's `params` takes the templates as `params["templates"]`, not inside
`method_kwargs` as the skipped test has it. Put the numbers in the PR
body.
[PR #4925](https://github.com/SpikeInterface/spikeinterface/pull/4925) is
the model: its body gives the context, the test, and the test's result on
`main` and with the fix.

## Where to work

The clone at `~/projects/spikeinterface` has another branch checked out,
and other branches with work on them; leave them as they are. Make a
branch from its `main`, which was at upstream's 7be675c89 on 2026-11-07
(the fork's `origin/main` is 78 commits behind), in a new worktree beside
the clone (`git worktree add`). The clone's `.venv` has zarr 2.18.7, and
`main` requires zarr 3; on 2026-11-07, with the clone on a branch one
commit ahead of `main`, importing spikeinterface from that `.venv` failed
on a zarr 3 name in `core/node_pipeline.py`. So make a new environment in
the worktree (`pyproject.toml` has a `test-sortingcomponents` dependency
group, which lacks the pandas that `get_run_times` and
`get_performance_by_unit` import). ttm-ws's `.venv` keeps zarr below 3 and
cannot run `main` either.

## Until a release has the fix

The carry (`docs/sorting_pipeline.md` step 5) runs circus-omp from the
pinned 0.105.4 through `ttm.matching.PerGroupMatching`, and
`ttm.carry.amplitude_bounds` sets no upper bound. ttm-ws keeps zarr below 3
and `main` requires zarr 3, so until a release that ttm-ws can pin has the
fix, the carry can use it only as a copy in `packages/ttm`: a subclass of
`CircusOMPPeeler` with the PR's `compute_matching`, inserted into
`matching_methods` by its module, chosen through `CarryParams.method`,
with a `--method` option on `ttm-sort` and a test that runs without the
server's data. `ttm.matching` must import that module before it looks the
method up in `matching_methods`, and so must the copy of `_bake.py` in
item 2 below. Never edit the pinned package.

Before the carry adopts it, compare stock and fixed on TTM-003, in a new
`investigations/` directory. "Large" below means an amplitude over 10 times
the median of the unit's accepted fits in that window of the current run.

1. Chunks. Replay 200 or more 1 s chunks with `replay_omp.py`'s setup,
   drawn over windows and tetrodes of both recordings. It names a chunk by
   a fit in it (`exp:w:frame:unit`), so draw the fits from the run's
   `carry/spikes_wNN.npz` (reason code 0 is accepted): half large fits,
   including the windows in `results/template_changes.csv`, and half fits
   in chunks without a large fit. Leave out fits inside the tetrode's bad
   intervals, taken from the bad-period table
   (`<session>/bad_periods/bad_periods.csv`), not from reason code 5, which
   the carry gives only to fits above its snr floor. Most of TTM-003-48H's
   large fits are in bad intervals: 532,965 of its 706,907 are in window
   54. Stratify the draw by recording and tetrode and fix its seed. Per
   chunk, for stock and fixed, report:
   - the large fits in the output (expected: none with the fix);
   - the energy of the whitened chunk without its margins, after
     subtracting all output fits at their output amplitudes, as the ratio
     fixed over stock on the chunks without large fits (on the others it
     favours the fix by construction);
   - the number of output fits, the amplitudes of fits in both outputs,
     and run time.
2. Ground truth. Score both on the carry bake-off's hybrid
   (`investigations/carry-bakeoff/README.md`, sections "Ground truth" and
   "The aligned reference on the hybrid"), with
   `BAKE_REFERENCE=aligned_seed`: its seed bank was sorted on the aligned
   binary, as production's is, and its per-tetrode row is the one
   `docs/sorting_pipeline.md` quotes. Copy `_bake.py`, `run_arm.py` and
   `score.py` into the new directory, since `run_arm.py`'s arms are
   hard-coded in `ARMS` and `score.py` reads arms only under `<BAKE>/arms`,
   the closed bake-off's folder. `run_arm.py` writes elsewhere with
   `--root`; change the copied `score.py` to read from there too. Keep the
   copied `_bake.py`'s `BAKE` pointing at the bake-off's `v2_aligned_seed`
   folder, where `gt.npz`, `bank_start.npz` and `whiten_W.npz` are, and
   register the fixed matcher in it. Run the per-tetrode arm
   `W_s45_c50_lnb_b2` (the closest to the carry) twice on the current
   code, with circus-omp and with the fixed matcher (an arm's `method`),
   rather than reusing its old output, and compare recall and precision
   per ground-truth unit. The hybrid predates the int16 production binary.
3. A full run. On 2026-11-08 TTM-003-48H-2 was sorted again with the
   pinned fix and the guard into `sortings_carry/locomp`, with `M`
   standing for
   `/nvme/neuropixels/tetrode_data/2026-11-03_09-01-38/sortings_carry/main`,
   the same carry with the guard and circus-omp as released:

   ```
   ttm-sort all --manifest subjects/ttm-003/experiments/TTM-003-48H-2.toml \
       --run locomp \
       --binary M/binary --whitening M/whitening.npz --bank M/bank0.npz \
       --reseed-sorts M/reseed_sorts \
       --pulses subjects/ttm-003/results/laser_pulses_2026-11-03_09-01-38.csv --no-pulse-relax
   ```

   Its parameters match `M/carry_params.json`, so only the matcher differs
   (the `pulses` path is relative to the repo root). The fits the guard
   reset, counted per window in the log, are large amplitudes the fix
   leaves. Never write into `M` or `main_noguard`. Re-seeded units get ids
   from 2000 up in the order they are added, and which clusters are added
   depends on the bank, so match units between the runs by template: for
   example, pair each unit with the unit of the same tetrode whose template
   in the same window's bank has the largest cosine, and report the cosines
   (`investigations/carry-large-amplitudes/guard_run.py` pairs `M` and
   `main_noguard` this way, under their names before 2026-11-08,
   `amp_guard` and `main`). Compare template changes between windows,
   whether unit 2001's counterpart keeps accepted fits after window 37,
   accepted fits per unit and window, and run time. For run time compare
   the per-window "match N min" lines of the two logs: `M`'s carry took
   11.5 h, reading its re-seed sorts from `M/reseed_sorts` as the new run
   does, but the new run shared the server with TTM-003-48H's. `M`'s
   `carry/` takes 47 GB, and the export, multi-unit and analyzer stages
   after it about 7.4 GB more. TTM-003-48H was sorted the same way at the
   same time, from its own `main`'s binary, whitening, seed bank and
   re-seed sorts, into its `sortings_carry/locomp`, as the candidate for
   its production sorting.

## Decisions I keep

- Whether to share a chunk of TTM-003 with the issue, and when to file.
- Whether the carry adopts a fixed matcher. It is a pipeline default. On
  2026-11-08 I pinned the LocOMP fix, so new sorts use it. On 2026-11-09
  I chose to keep circus-omp with the fix and make its sortings of the
  two recordings their `main`, which they became the same day.
- Whether to re-run the carry and the stages after it on TTM-003-48H. Its
  sorting is in use. It was sorted again with the fix on 2026-11-08
  (step 3), and that run became its `main` on 2026-11-09; the run before
  is `main_noguard`.

On 2026-11-07 I adopted a guard in the carry as the interim measure, with
a re-run of TTM-003-48H-2; it is described in `docs/sorting_pipeline.md`
step 5. On 2026-11-08 the re-run became TTM-003-48H-2's
`sortings_carry/main`, and the run without the guard was renamed
`main_noguard`. On 2026-11-09 the guarded run was renamed
`main_stockguard` and step 3's `locomp` became `main`. In step 3 and in
"Until it is fixed", `main` and the run in `M` mean the guarded run, now
in `main_stockguard`; the shared files are still in `M`.

## Until it is fixed

In `main_noguard`, unit 2001 of TTM-003-48H-2 has no accepted fits after
window 37, about 19 h into the recording, after its template became 53
times too large. In `main` it has accepted fits in every window from 13
to 95; `main_noguard` accepts 47 % of them as unit 2000, 22 % as its own
2001 (all before window 38) and 4 % as 2009, and fits another 18 % as
2000 without accepting them (`investigations/carry-large-amplitudes/`,
"The guarded run").
