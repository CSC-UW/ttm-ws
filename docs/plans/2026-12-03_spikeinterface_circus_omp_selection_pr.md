---
title: A spikeinterface issue and PR for circus-omp selecting under its amplitude bounds
updated: 2026-12-03
---

# spikeinterface: circus-omp selects templates under its lower amplitude bound

Not filed. Whether the behaviour is intended is not known, so this is a
question for the maintainers with an option attached, not a bug report.
On 2026-12-03 the option was committed on my fork's
`circus-omp-duplicate-atoms-0.105.4` (the branch ttm-ws pins, on 0.105.4
with the LocOMP fix of `2026-11-07_spikeinterface_circus_omp_pr.md`), and
the carry uses it by default (signed off 2026-12-03). Open an issue that
asks why the selection ignores the bounds, with a PR that adds the option
and changes no default, and push or open nothing upstream without my
go-ahead. Check spikeinterface's current `main` and search its issues
again first: on 2026-12-03 `main` (ba38e4d83) had the same selection line
and a search found no issue about it. The measurements are in
`investigations/pipeline-reevaluation/README.md`, from `omp_gated.py` on.

## The behaviour

`CircusOMPPeeler.compute_matching` (`sortingcomponents/matching/circus.py`)
selects, in each pass, the best template at each peak of the scalar
products where `products / norm > 0.25` (`cond_1`). The constant does not
depend on the `amplitudes` argument. The bounds enter only twice: the
`max_failures` stop counts passes in which the number of selected spikes
within the bounds does not rise, and the output keeps only spikes within
them. With a lower bound above 0.25, which the default `[0.6, np.inf]` is,
a spike selected between 0.25 and its bound is re-fitted with the others.
If a re-fit lifts it over the bound it is returned; otherwise it is held to
the end and never returned, but its amplitude has taken part in its
neighbours' fits. The constant came in with 275e5017c ("Sc2 fixes",
2024-10-09), first released in 0.102.0, with the selection of several
peaks per pass; neither the commit nor the code says why 0.25. How the
original SpyKING CIRCUS treats fits outside the bounds was not read.

What it does, on TTM-003 with the carry's bounds (2.5 sd of each
template's matched-filter noise over its norm, at least 0.2; median 0.46 on
48H, over 0.25 for 98 % of templates):

- circus-omp returned about as many fits on the traces negated, or with a
  random phase shift per frequency on all four wires, as on the native
  traces, template by template, with either selection: stock 605,000
  native, 641,000 negated, 678,000 scrambled in 720 tetrode-seconds
  (`negated_fits.py`).
- Selecting only over the larger of 0.25 and the template's bound returned
  204 million fits against 403 million over 48H's first 24 windows
  (`compare_native_matcher.py`), and took 0.44 of the matching time on the
  template hybrid in one batch and 0.29 on the peel design folder's
  real-spike hybrid (`hybrid_gated`).
- Without an admission step, on the real-spike hybrid, it found 0.8 points
  fewer template copies and 1.8 fewer real spikes; four fifths of those
  were fitted under 4.5 sd by the stock selection.
- After the carry's admission, found at an equal false rate was within 0.02
  or higher with the option, but for up to 0.05 at the lowest false rates
  on copies carrying a real noise snippet (`admit_hybrid_gated.py`).

So on these data the held spikes cost half the matching time and change
little after admission. Whether that holds for spykingcircus2's own bounds
(per-template, from the templates' similarity, when `amplitudes` is None)
and on dense probes was not measured.

## What the PR could do

1. Add `select_within_bounds` (default False) to `CircusOMPPeeler`: with
   True, `cond_1` compares each peak with the larger of 0.25 and its
   template's lower bound. Scalar bounds (a list) and per-template bounds
   (an array of shape (templates, 2), as when `amplitudes` is None) both
   work. The fork's commit does this in 19 lines and keeps the default
   path's output identical (on 20 s of two 48H windows, three tetrodes).
2. In the issue, ask whether 0.25 is meant as a fixed floor for selection
   or should follow the bounds, and whether the maintainers want the
   option, a change of default, or neither. A change of default changes
   spykingcircus2's output.
3. The PR touches the same function as #4950 (LocOMP) but not the same
   lines; base it on `main` and say in the body that it is independent.

## The test

The fork's commit adds `test_circus_omp_select_within_bounds` to
`sortingcomponents/matching/tests/test_template_matching.py`: two noiseless
rank-1 templates, a full-size spike and a spike at 0.4 of the other
template 12 samples later. With a lower bound of 0.2 both selections
return both spikes at 1 and 0.4. With 0.6, the default selection holds
the small spike and returns the large one at 1.00; with the option the
small spike is not selected and the large one comes out at 0.81, its
amplitude taking the overlap. The test shows what the option changes, not
that either is right. For the PR body, a `MatchingStudy` on generated
ground truth with `amplitude_std` set (the generators' default gives every
spike its template's size) for both settings: recall, precision and run
time.

## Where to work

The commit is on the fork's `circus-omp-duplicate-atoms-0.105.4` in the
clone at `~/projects/spikeinterface-ttm-pin` (a single-branch clone made
for it). For the upstream PR, make a branch from upstream `main` in a new
worktree of `~/projects/spikeinterface`, leaving its checked-out branches
alone, with an environment that has zarr 3, as the LocOMP plan's "Where to
work" says; ttm-ws's `.venv` keeps zarr below 3 and cannot run `main`.

## Until a release has it

ttm-ws pins the fork's branch with the option, and `ttm.carry.match_window`
passes `select_within_bounds=CarryParams.gated_selection` (default True) to
circus-omp. `ttm-sort --no-gated-selection` selects as before, and a run
recorded before 2026-12-03 reads as without it (`_params_dict`). The
investigation scripts' runtime patch (`omp_gated.py`) and file copy
(`circus_gated.py`) return the same fits as the option.
