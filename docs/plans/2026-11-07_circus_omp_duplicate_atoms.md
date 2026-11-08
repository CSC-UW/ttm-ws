---
title: circus-omp selects atoms it already holds; fix the carry's matcher and report it upstream
updated: 2026-11-07
---

# circus-omp selects atoms it already holds

The evidence is in `investigations/carry-large-amplitudes/` (README, scripts
and results). Read its README first; this plan does not repeat its tables.

## The problem

The carry (`docs/sorting_pipeline.md` step 5) matches each tetrode with
SpikeInterface 0.105.4's circus-omp. circus-omp works on a grid of atoms,
one per template and sample, and nothing stops it from selecting an atom it
has already selected; each selection of an atom is a copy of it. In the two
chunks replayed so far (TTM-003-48H, windows 6 and 91, cases A and B of the
investigation):

- The later copies got rows in the matcher's triangular factor with pivots
  of 2.4e-7 and 3.6e-7, two and three times the float32 machine epsilon. The
  check meant to stop dependent atoms (`Lkk <= omp_tol`, with `omp_tol` the
  float32 epsilon) let them through.
- A later solve that included the copies (in case A, one selection after the
  last copy) gave them huge amplitudes of both signs. In case A they sum to
  1.0, about the atom's amplitude before; in case B to about 0.
- All copies write to the same cell of the amplitude grid, and the last
  write is kept. Negative values are below the lower bound and are dropped
  from the output, so one huge amplitude is stored with the fit.
- In case B the same solve gave unit 36's atom 4,449,540, 274 samples from
  the copies, so that its template does not overlap theirs. Each atom's row
  of the factor was computed when that atom was selected, against the atoms
  then fewer than 180 samples from it, so a solve mixes rows computed
  against different sets of atoms; that this is how the error spreads is my
  reading, not measured.

What the large amplitudes do in the two final 48 h sortings of TTM-003
(whether every one of them comes from repeated selections has not been
checked beyond the two chunks):

- Outside bad intervals, 30,541 fits (TTM-003-48H) and 22,279
  (TTM-003-48H-2) have amplitudes over 10 times their unit's median in the
  window, 3,219 and 3,284 of them accepted. Every one of the 96 windows of
  each recording has some.
- The template update subtracts the tetrode's accepted fits at their stored
  amplitudes from the window before taking snippets. For each of the five
  changes over 0.3 of a unit's template between windows, a replay of that
  window's update with the large fits set to their unit's median keeps the
  template's norm within 1 % of its value before the window. Unit 2001 of
  TTM-003-48H-2 (TT2) got a template 53 times too large after window 37 and
  has no accepted fits in windows 38 to 95 (the last 29 h).
- In those five replays, setting the large fits to the median changed the
  tetrode's accepted fits by -18 to +8, so the stored amplitudes do not
  change admission much. A fixed matcher changes more than the stored
  amplitudes, so this says nothing about its effect on admission.
- The analyzer's multi-unit stage refits amplitudes itself and does not read
  the stored ones, but it works on the sorting that the corrupted templates
  produced.

On 2026-11-07, upstream `main` (commit 7be675c89, fetched 2026-11-06 into
the clone at `~/projects/spikeinterface`) had the same `compute_matching`,
and a search of the upstream issues found none about this.

## Where the code is

- `CircusOMPPeeler.compute_matching` in
  `spikeinterface/sortingcomponents/matching/circus.py`, installed under
  `.venv/lib/python3.14/site-packages/`. The relevant parts are:
  - the loop `for peak_index in peak_indices`;
  - the pivot check `if Lkk <= omp_tol: break`, which ends the whole pass;
  - the solve with `potrs` over `is_in_vicinity`;
  - the write `final_amplitudes[sub_selection[0], sub_selection[1]] =
    new_amplitudes`.
- In the carry, `ttm.matching.PerGroupMatching` builds one matcher per
  tetrode from `matching_methods[method]`. `ttm.carry.CarryParams.method` is
  `"circus-omp"`, `ttm.carry.amplitude_bounds` sets the lower bound with no
  upper bound, and `ttm.carry.match_window` runs the matching in 1 s chunks.
- `investigations/carry-large-amplitudes/replay_omp.py` reruns the matcher
  on one tetrode for the 1 s chunk that holds a given fit, exactly as the
  carry did; its output equals the stored fits. `omp_trace` in it is an
  instrumented copy of `compute_matching` (numpy engine and the
  `max_failures` stop only). It records every selection with its pivot, and
  the amplitudes of one atom after each solve, and has a `skip_duplicates`
  option.
- `investigations/carry-large-amplitudes/replay_rebuild.py` reruns one
  tetrode's scoring, admission and template update in one window from the
  stored fits. `accepted_per_window.py` counts each unit's accepted fits per
  window; it reads `sortings_carry/main` and needs its run directory made an
  argument to read another run.

## Candidate fixes

1. Skip atoms that already have a copy: do not select such an atom again,
   and set its scalar product to minus infinity. This was tried only on the
   two replayed chunks (`results/replay_omp_skip.csv`):
   - the largest amplitude in the output fell from 530,242 and 4,449,540 to
     3.43 and 1.83;
   - the two large fits' atoms got 1.40 and 0.89;
   - the outputs also gained 11 and 26 fits, 23 and 68 fits were in one
     output only, and of the fits in both with a stock amplitude of 10 or
     less, 27 of 274 and 65 of 554 changed amplitude by over 0.05.
2. Refine instead of adding: when the best atom already has a copy, re-solve
   the amplitudes of the atoms near it without adding a row. Untested.
3. A consistent factor: solve each set of nearby atoms with a factor of that
   set's own Gram matrix, or by least squares, instead of assembling rows
   computed against different sets. If the mixed rows are what spreads the
   error (case B), this would stop it, at a cost to measure. Untested.
4. A larger `omp_tol` alone does not work as the code stands. A pivot at or
   below it breaks out of the pass, so an atom that stays the best would end
   every pass and stop matching in the chunk.

Whichever fix is chosen, check that no other near-dependent selection, such
as one template at two adjacent samples, still produces large amplitudes.

## Evaluation

Compare stock and fixed head to head, as `CLAUDE.md` asks under "Analysis
practice", and put the work in a new `investigations/` directory with a
README and a row in `investigations/README.md`.

1. Chunks. Replay 200 or more 1 s chunks with `replay_omp.py`'s setup, drawn
   over windows and tetrodes of both recordings: half from chunks holding a
   large fit of the current run, including the windows of the five template
   changes
   (`investigations/carry-large-amplitudes/results/template_changes.csv`),
   and half from chunks without one. Per chunk, for stock and fixed:
   - output fits over 10 times the median amplitude of their unit's accepted
     fits in that window of the current run (expected: none with the fix);
   - the energy of the whitened chunk after subtracting all output fits at
     their amplitudes. In chunks with large fits this favours the fix by
     construction, so judge it on the chunks without: the fix should not
     raise it (report the per-chunk ratio);
   - the number of output fits, and the amplitudes of fits in both outputs;
   - run time.
2. Ground truth. The carry bake-off's hybrid adds 21 known units to the
   first 12 windows of TTM-003-48H
   (`investigations/carry-bakeoff/README.md`, sections "Ground truth" and
   "The aligned reference on the hybrid"). Use the aligned-reference
   version, which matches the production reference:
   `sortings_seed42_pcafix/carry_bakeoff/v2_aligned/` on the session
   directory, with its `hybrid_binary`, `gt.npz`, `gt_plan.json`,
   `bank_start.npz` and `whiten_W.npz`.
   `investigations/carry-bakeoff/score.py` scores arms of the bake-off's own
   carry (`_bake.py`, arms under `arms/<name>` with an `arm.json`,
   ground-truth unit ids 1000 + i), not `ttm-sort` runs. Both read and write
   `carry_bakeoff/v2` (the global reference) unless `BAKE_REFERENCE=aligned`
   is set. The arms are hard-coded in `run_arm.py`'s `ARMS`, so copy
   `_bake.py`, `run_arm.py` and `score.py` into the new investigation
   directory. Take the per-tetrode arm `W_s45_c50_lnb_b2` (the closest to
   the production carry), run it once with circus-omp on today's code rather
   than reusing its old output in `v2_aligned/arms`, and once with the fixed
   matcher (`_bake.py`'s matching takes a `method` name), and compare recall
   and precision per ground-truth unit. The hybrid predates the int16
   production binary; say so with the results.
3. A full run. `ttm-sort` has no option for the matcher yet; add one (for
   example `--method`, recorded in `carry_params.json`). Then run the carry
   on TTM-003-48H-2 into a new run directory, with `M` standing for
   `/nvme/neuropixels/tetrode_data/2026-11-03_09-01-38/sortings_carry/main`:

   ```
   ttm-sort carry --manifest subjects/ttm-003/experiments/TTM-003-48H-2.toml \
       --run <name> --method <the fixed matcher> \
       --binary M/binary --whitening M/whitening.npz --bank M/bank0.npz \
       --reseed-sorts M/reseed_sorts \
       --pulses subjects/ttm-003/results/laser_pulses_2026-11-03_09-01-38.csv --no-pulse-relax
   ```

   The re-seed sorts are MountainSort5 sorts of single windows and do not
   depend on the matcher. The other parameters match the main run's
   `carry_params.json`, so only the matcher differs. Never write into
   `sortings_carry/main`. Re-seeded units get ids from 2000 up in the order
   they are added, and which clusters are added depends on the bank, so
   match units between the runs by template, not by id. Compare with the
   current run:
   - template changes between windows;
   - whether the counterpart of unit 2001 keeps accepted fits after window
     37;
   - accepted fits per unit and window;
   - run time (the current run of TTM-003-48H-2 took about 13 h).

   Check `df -h /nvme` first.

## Constraints

- Never edit the pinned spikeinterface. Write the fix in `packages/ttm`, for
  example as a subclass of `CircusOMPPeeler` with a corrected
  `compute_matching`, chosen through `CarryParams.method`.
  `ttm.matching.PerGroupMatching` and the bake-off's `_bake.py` both look
  the method up in SpikeInterface's `matching_methods` dict
  (`spikeinterface.sortingcomponents.matching.method_list`), so register the
  new method by inserting it into that dict when the ttm module that defines
  it is imported (this does not edit the package); `_bake.py`'s copy must
  import that module.
- Add tests that run without the server's data. The best would be synthetic
  traces on which stock circus-omp selects an atom twice, if such traces can
  be built.
- The library stays subject-agnostic and free of `/nvme` and `/Volumes`
  paths.

## Decisions I keep

- Whether the carry adopts a fixed matcher. It is a pipeline default.
- Whether to re-run the carry and the stages after it on TTM-003-48H-2 and
  TTM-003-48H. Both sortings are in use.
- Whether to add a guard in the carry instead or meanwhile, resetting large
  amplitudes before scoring and the template update. The replay set them to
  the median of the unit's accepted fits in the window, taken from the
  stored run; a live guard needs a reference that does not depend on that
  window's admission, such as the previous window's median or a fixed bound
  in template units. In replay it kept the norms of all five templates
  within 1 % and changed the reason code of 0.0025 to 0.013 % of the
  tetrode's fits.
- Whether to file upstream. Draft the SpikeInterface issue, and a PR if the
  fix is small, with a reproduction, in the manner of
  `docs/plans/2026-11-04_spikeinterface_pc_metrics_pr.md`, and file nothing
  without my go-ahead.

## Until it is fixed

Unit 2001 of TTM-003-48H-2 has no accepted fits after window 37, about 19 h
into the recording, after its template became 53 times too large. Where its
spikes went was not tested; do not read its absence as the unit falling
silent.
