"""Run one matcher arm of the carry bake-off on the hybrid ground truth.

The arms are the carry bake-off's production candidate
(``W_s45_c50_lnb_b2_dt2`` in ``investigations/carry-bakeoff/run_arm.py``:
per tetrode, whitened, snr >= 4.5, peeled cosine >= 0.5, a >= 0.5 of the
unit's median fit, refractory 1.5 ms, the in-pulse rule, blend 0.2) with the
matcher varied, plus its joint masked counterpart
(``W_joint_masked_s45_c50_lnb_b2``):

- ``omp``: circus-omp with the bake-off's floor (a >= max(0.2, 2.5 sigma / |t|));
- ``wob``: wobble (``_wobble_amp.WobbleScaled``, its fitted scale as the
  amplitude), threshold in whitened energy units, approx_rank 4 (exact on four
  wires), jitter 8, amplitude variance 1, refractory 10 frames, every wire
  visible, scale from 0.

Each arm runs in one spikeinterface tree, put first on PYTHONPATH:
``stock`` is 0.105.4 (~/projects/spikeinterface-0.105.4), ``fixed`` is
0.105.4 with the circus-omp fix (LocOMP, 3378ab1) and the wobble fix
(e5c4348c2) cherry-picked (~/projects/spikeinterface-matching-fixes-0.105.4,
branch ``matching-fixes-0.105.4``). The script refuses an arm whose tree does
not match. ``A_`` arms keep the starting templates (windows 0 and 1), ``C_``
arms carry them per tetrode and ``J_`` arms jointly (windows 0 to 11).
Output goes to ``<bake>/matchers/<name>/``, with ``matcher.json`` recording
the tree, the reference and the matcher settings. ``<bake>`` follows
``_bake``'s ``BAKE_REFERENCE``: ``carry_bakeoff/v2`` (global median, the
default) or ``carry_bakeoff/v2_aligned_seed`` (``aligned_seed``: the aligned
median and the seed bank re-sorted on it, as production).

Run: [BAKE_REFERENCE=aligned_seed] PYTHONPATH=<tree>/src .venv/bin/python investigations/carry-matchers/run_matchers.py NAME
     [--windows 0-11] [--n-jobs 16] [--workers 8]
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import pathlib
import subprocess
import sys

import numpy as np

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "carry-bakeoff"))
import _bake as bk  # noqa: E402
import _wobble_amp  # noqa: E402,F401  (registers "wobble-scaled")
from _bake import Arm  # noqa: E402
from run_arm import RECIPES  # noqa: E402

import spikeinterface as si  # noqa: E402

TREES = {"stock": "a062c74e9", "fixed": "438284050"}
ROOT = bk.BAKE / "matchers"
PROD = dict(amp_rel=0.5, snr_floor=4.5, gate=("cos_pl", 0.5), refractory_ms=1.5, recipe=RECIPES["lnb_b2"],
            match_floor=(0.2, 2.5), pulse_rule=(2.5, 0.3, 0.5), drop_bad=True, amp_ref="median", whiten=True)
FROZEN = dataclasses.replace(RECIPES["lnb_b2"], blend=0.0)


def wobble_kwargs(threshold: float) -> dict:
    return {"parameters": {"threshold": float(threshold), "approx_rank": 4, "jitter_factor": 8,
                           "amplitude_variance": 1.0, "refractory_period_frames": 10, "visibility_threshold": 0.0,
                           "scale_min": 0.0, "scale_max": float("inf")},
            "engine": "numpy", "shared_memory": True}


# name -> (arm, tree, matcher kwargs beyond the arm's)
ARMS: dict[str, tuple[Arm, str, dict | None]] = {}
for tree in TREES:
    ARMS[f"A_omp_{tree}"] = (Arm(f"A_omp_{tree}", **{**PROD, "recipe": FROZEN}), tree, None)
    ARMS[f"C_omp_{tree}"] = (Arm(f"C_omp_{tree}", **PROD), tree, None)
    ARMS[f"J_omp_{tree}"] = (Arm(f"J_omp_{tree}", per_tetrode=False, masked=True, **PROD), tree, None)
    for t in (0, 50):
        ARMS[f"A_wob_{tree}_t{t}"] = (Arm(f"A_wob_{tree}_t{t}", method="wobble-scaled", **{**PROD, "recipe": FROZEN}),
                                      tree, wobble_kwargs(t))
        ARMS[f"C_wob_{tree}_t{t}"] = (Arm(f"C_wob_{tree}_t{t}", method="wobble-scaled", **PROD), tree,
                                      wobble_kwargs(t))

_match = bk.match
_EXTRA: dict = {}


def match(recording, templates, *, per_tetrode, amplitudes, n_jobs, method="circus-omp", extra=None):
    if method == "wobble-scaled":
        assert per_tetrode, "wobble arms run per tetrode"
        return _match(recording, templates, per_tetrode=True, amplitudes=None, n_jobs=n_jobs, method=method,
                      extra=_EXTRA["wobble"])
    return _match(recording, templates, per_tetrode=per_tetrode, amplitudes=amplitudes, n_jobs=n_jobs,
                  method=method, extra=extra)


bk.match = match


def tree_info() -> dict:
    src = pathlib.Path(si.__file__).resolve().parents[1]
    head = subprocess.run(["git", "-C", str(src), "rev-parse", "--short=9", "HEAD"], capture_output=True,
                          text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", str(src), "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip()
    return {"spikeinterface": si.__file__, "version": si.__version__, "head": head, "dirty": bool(dirty),
            "wobble_fixed": _wobble_amp.FIXED}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name", choices=sorted(ARMS))
    ap.add_argument("--windows", default=None, help="default 0-1 for A_ arms, 0-11 otherwise")
    ap.add_argument("--n-jobs", type=int, default=16)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    arm, tree, extra = ARMS[a.name]
    info = tree_info()
    if info["head"] != TREES[tree] or info["dirty"]:
        sys.exit(f"{a.name} needs the {tree} tree at {TREES[tree]}, clean; have {info}")
    if extra is not None:
        _EXTRA["wobble"] = extra
    lo, hi = (int(v) for v in (a.windows or ("0-1" if a.name.startswith("A_") else "0-11")).split("-"))
    bank = bk.Bank.load(bk.BAKE / "bank_start.npz")
    groups = np.asarray(si.load(bk.HYBRID).get_property("group")).astype(int)
    bank = bk.whiten_bank(bank, bk.whitening_matrix(True), groups)
    out = ROOT / arm.name
    out.mkdir(parents=True, exist_ok=True)
    (out / "matcher.json").write_text(json.dumps({"tree": tree, **info, "reference": bk.REFERENCE,
                                                  "method": arm.method, "method_kwargs": extra},
                                                 indent=2, default=str))
    bk.log(f"{arm.name}: {arm}; {info}")
    bk.run_carry(arm, bank, out, windows=range(lo, hi + 1), n_jobs=a.n_jobs, workers=a.workers)


if __name__ == "__main__":
    main()
