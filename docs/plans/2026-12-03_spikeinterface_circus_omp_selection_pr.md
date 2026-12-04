---
title: A spikeinterface issue and PR for circus-omp's selection threshold and peak search
updated: 2026-12-03
---

# spikeinterface: circus-omp's unselectable peaks block its search

Not filed. An issue is drafted (the text is under "The issue" below) and
was handed on 2026-12-03 to the spikeinterface session that manages
spike-sorting-sensei (spikeinterface-f0 that day), which takes it upstream;
open nothing upstream without my go-ahead. Before filing, check
spikeinterface's current `main` and its issues again: on 2026-12-03
`main` (ba38e4d83) had the same loop, and the only related issue was
#4824 (open, 2026-10-02), whose author asks whether 0.25 matters and got
no answer. The measurements are in
`investigations/pipeline-reevaluation/README.md`, from
`select_within_bounds_generated.py` on.

## The behaviour

`CircusOMPPeeler.compute_matching` (`sortingcomponents/matching/circus.py`,
lines 411 to 417 on ba38e4d83), in each pass, takes the best template at
each sample (largest scalar product with the normalized templates), keeps
the samples whose product is the largest within `vicinity` samples (a
maximum filter over time, across all templates and channels), and only
then keeps those whose amplitude estimate is over 0.25. A peak under 0.25
is never selected or subtracted, so it stays the largest in its window in
every later pass and hides any smaller peak within `vicinity // 2`
samples. The original SpyKING CIRCUS (`circus/fitting.py`, lines 552 to
560 on master bf16ba09) takes its argmax only over atoms within the
amplitude limits.

The 0.25 also ignores the `amplitudes` argument (default lower bound
0.6): atoms between 0.25 and the bound are selected and refitted and
returned only if a refit lifts them over it. It came in with 275e5017c
("Sc2 fixes", 2024-10-09, first in 0.102.0).

On generated Neuropixels data (the setup of #4950's benchmark, default
bounds, 3 seeds, two amplitude settings), checking the 0.25 before
picking (leaving templates under it out of the argmax and the maximum
filter) adds 2.1 to 4.9 points of recall and
3.7 to 5.0 of precision per seed on 0.105.4 (whose circus-omp equals
main's but for one line), and 3.1 to 5.7 and 3.9 to 6.3 with #4950's
LocOMP, mostly on units whose template peaks under 5 times the noise.
93 % of the spikes it adds were outranked by an unselectable product when
0.105.4's loop ended. It returns 1.5 to 3.8 times as many fits on noise
alone. Its run times (7 to 44 % longer) came from 32-job runs on a shared
machine where load varied single runs up to threefold, so they need
measuring again before they are quoted. Raising the threshold to the lower
bound but still checking after picking, as `select_within_bounds` on
my fork does (below), loses 2.0 to 2.7 points of recall; checking the
bound before picking adds 0.4 to 0.6 points over checking 0.25 before
picking and triples the fits on noise.

On TTM-003's tetrodes the effect is small. On the real-spike hybrid,
after the carry's admission, checking the bound before picking is
within 0.013 of checking it after (`select_within_bounds`) at equal
false rates, and checking 0.25 before picking within 0.013 of checking it after
(0.105.4 with the LocOMP fix, as pinned); on
48H's noise controls checking the bound before picking keeps the
rejection of checking it after on TT9, TT13 and TT14 and accepts
4 % more native and 29 % more phase-surrogate spikes with the carry's
residual.

## The issue

The draft, in the session scratchpad on 2026-12-03, has: the mechanism
with the permalink; the original's order with its permalink; the
three-line change; the table on 0.105.4 and on #4950, each checking after and checking
before picking (labelled "masked" until 2026-12-03)
(recall, mean precision, mean recall by SNR, units with accuracy 0);
the per-seed gains in both amplitude settings; the attribution of the
added spikes to unselectable products; the cost (fits on noise, run
time); the 0.25 against the bounds, citing #4824; and two questions: is
the argmax-then-threshold order intended, and should the threshold follow
the lower bound. It offers a PR independent of #4950. Rebuild it from the
README's numbers if the scratchpad is gone. A copy is in
`~/projects/spikeinterface-circus-omp-notes/omp/selection_order/issue_draft_from_ttm-ws-c4.md`. The SNR it uses is a
template's largest absolute value on any channel over that channel's
noise level (`get_noise_levels`, MAD).

The draft's form is probably wrong. In #4950's thread Sam asks why the
LocOMP fix changes so little on this same benchmark, and LocOMP alone
adds 0.8 points of recall there (1.4 when checking before picking). So the finding may
be better as a comment answering him than as a new issue.

## What the PR could do

1. Check the selection threshold before picking: leave templates under
   it out of the argmax and the maximum filter. This changes circus-omp's default output and so
   spykingcircus2's; whether it should be the default, an option or
   nothing is the maintainers' call.
2. If they want the threshold to follow the bounds, check
   max(0.25, lower bound) before picking, for scalar and per-template bounds.
3. Either a commit in #4950 or a follow-up PR based on `main`, as the
   maintainers prefer. Both change `compute_matching`. #4950 is approved,
   and this changes the default output, which argues for a follow-up.
   Either way, with a test on generated data that fails on `main`, and
   the benchmark script. The toy with one large template and isolated small spikes on
   other channels does not fail on `main` (`omp_blocking_toy.py`), so the
   test needs overlapping units.

## Where to work

For the PR, a branch from upstream `main` in a new worktree of
`~/projects/spikeinterface`, leaving its checked-out branches alone, in an
environment with zarr 3, as the LocOMP plan says.

## My fork and the carry

My fork's branch `circus-omp-duplicate-atoms-0.105.4`
(`grahamfindlay/spikeinterface`, which ttm-ws pins) adds the circus-omp
parameter `select_within_bounds` (05ac652df), which raised the threshold
to the lower bound but still checked it after picking. Since c8d111d22
(2026-12-04) it checks the threshold before picking. ttm-ws turns it on
with `CarryParams.gated_selection=True` (signed off 2026-12-03; checking
before picking signed off 2026-12-04). It returns exactly what
`omp_masked.py`'s masked selection returned on 20 s of `t45s45`'s window 5.
No production sort uses it yet.
