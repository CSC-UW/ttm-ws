"""The carry's admission applied to the raw circus-omp output of the real-spike hybrid (hybrid_gated), per residual.

The hybrid (in the peel design folder, read only: wobble/design/real/hybrid_gated, from ../hybrid_snip and ../hybrid)
has 30 cases of 120 s from TTM-003-48H-2, each a tetrode's own bank plus 4 foreign units injected as template copies
(condition A), template copies each with a real noise snippet added (B) or real spike snippets (C), matched by circus-omp with the pipeline's bounds and its stock selection
("locprod") or selection gated at each template's lower bound ("gateprod"). Here each output is admitted with
spike_scores and admit at the carry's parameters (no pulses or bad periods), with the scores taken on three
residuals: "carry", left by every returned fit; and, from the carry's admission at its default floors and rescored
once, "admitted", left by the fits it admitted, and "mf45", left by those and the fits whose own size is at or over
the snr floor (a x template norm / sigma). On each residual the admission is repeated over a grid of snr floors
(SNR_FLOORS) and shape floors (COS_FLOORS), the other parameters at their defaults. Foreign units are scored as
hybrid_gated/score.py does (an injected spike is found by an accepted fit of its unit within 3 samples, one to one;
false is the unit's accepted fits that match none; in C only the injected spikes, spk_ok). Writes OUT_PREFIX.csv
(per condition, selection, residual and floors: foreign units' injected, found and false pooled, and own units'
accepted spikes) and OUT_PREFIX_units.csv (per case and unit at the default floors), and prints the pooled table
at the default floors.
With --extra DIR it also admits match_hybrid_masked.py's output in DIR ("maskprod" as "masked", "unbprod" as
"unblocked"), for the families found there.
~/projects/ttm-ws/.venv/bin/python admit_hybrid_gated.py OUT_PREFIX [--conds A B C] [--jobs 16] [--extra DIR]
"""
import argparse
import itertools
import os
import sys

DESIGN = os.path.expanduser("~/projects/spikeinterface-circus-omp-notes/wobble/design/real")
sys.path[:0] = [f"{DESIGN}/hybrid", f"{DESIGN}/hybrid_snip", DESIGN]

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

OUT = f"{DESIGN}/hybrid_gated/out"
SELECTIONS = {"locprod": "stock", "gateprod": "gated"}
EXTRA = {"maskprod": "masked", "unbprod": "unblocked"}
RESIDUALS = ("carry", "admitted", "mf45")
SNR_FLOORS = (4.0, 4.5, 5.0, 5.5, 6.0, 7.0)
COS_FLOORS = (0.3, 0.4, 0.45, 0.5, 0.55, 0.6)


def match(gt, out, tol=3):
    """hybrid_gated/score.py's rule: each injected spike takes the first unused fit within ``tol`` samples."""
    hg, ho = np.zeros(len(gt), bool), np.zeros(len(out), bool)
    for i, g in enumerate(gt):
        for q in range(np.searchsorted(out, g - tol), np.searchsorted(out, g + tol, side="right")):
            if not ho[q]:
                ho[q] = hg[i] = True
                break
    return hg, ho


def one(key, cond, extra=None):
    import dataclasses

    import prep
    import prep_snip
    from ttm import capture as cp
    from ttm import carry as cr

    d = prep_snip.load(key, cond)
    z = np.load(f"{prep.CASES}/{key}.npz")
    c = np.load(f"{prep_snip.CASES}/{key}.npz")
    n_own, T = int(z["n_own"]), z["T"].astype(np.float32)
    fs = float(z["fs"])
    params = cr.CarryParams()
    assert int(z["nbefore"]) == params.nbefore and T.shape[1] == params.nbefore + params.nafter
    gt_t, gt_u = z["gt_t"], z["gt_u"]
    gk = c["spk_ok"] if cond == "C" else np.ones(gt_t.size, bool)
    rows = []
    sources = [(OUT, fam, sel) for fam, sel in SELECTIONS.items()]
    if extra:
        sources += [(extra, fam, sel) for fam, sel in EXTRA.items() if os.path.exists(f"{extra}/{key}__{cond}__{fam}.npz")]
    for folder, fam, sel in sources:
        r = np.load(f"{folder}/{key}__{cond}__{fam}.npz")
        n = prep.CHUNK * prep.SECONDS
        x = np.ascontiguousarray(d["Y"][prep.M : prep.M + n], dtype=np.float32)
        noise, _ = cp.noise_mad_excised(x)
        o = np.argsort(r["hyb_t"], kind="stable")
        fl, lab = r["hyb_t"][o].astype(np.int64), r["hyb_u"][o].astype(np.int64)
        amp = cr.guard_amplitudes(r["hyb_a"][o].astype(np.float64), params)
        sigma = r["sigma"].astype(np.float64)
        tn = np.sqrt((T.astype(np.float64) ** 2).sum(axis=(1, 2)))

        def scores(model_amps):
            return cr.spike_scores(x, fl, lab, model_amps, T, noise, sigma, params.nbefore, params.nafter)

        def admit(sc, p=params):
            return cr.admit(fl, lab, amp, sc["snr"], sc["cos_pl"], len(T), p, fs=fs, a=0, n_frames=n)[0]

        sc0 = scores(amp)
        r0 = admit(sc0)
        keep_mf = (r0 == 0) | (amp * tn[lab] / sigma[lab] >= params.snr_floor)
        scs = {"carry": sc0, "admitted": scores(np.where(r0 == 0, amp, 0.0)),
               "mf45": scores(np.where(keep_mf, amp, 0.0))}
        for (res, sc), snr_f, cos_f in itertools.product(scs.items(), SNR_FLOORS, COS_FLOORS):
            acc = admit(sc, dataclasses.replace(params, snr_floor=snr_f, cos_floor=cos_f)) == 0
            for j in range(len(T)):
                mine = fl[acc & (lab == j)]
                row = dict(case=key, cond=cond, selection=sel, residual=res, snr_floor=snr_f, cos_floor=cos_f, unit=j,
                           foreign=j >= n_own, fits=int((lab == j).sum()), accepted=int(mine.size))
                if j >= n_own:
                    g = np.sort(gt_t[gk & (gt_u == j)])
                    hg, ho = match(g, mine)
                    row.update(injected=int(g.size), found=int(hg.sum()), false=int((~ho).sum()))
                rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_prefix")
    ap.add_argument("--conds", nargs="+", default=["A", "B", "C"])
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--extra")
    args = ap.parse_args()
    keys = sorted(f.split("__")[0] for f in os.listdir(OUT) if f.endswith("__A__locprod.npz"))
    parts = Parallel(n_jobs=args.jobs)(delayed(one)(k, cond, args.extra) for k in keys for cond in args.conds)
    R = pd.DataFrame([r for p in parts for r in p])
    write(R, args.out_prefix)


def write(R, out_prefix):
    keys = ["cond", "selection", "residual", "snr_floor", "cos_floor"]
    pooled = R[R.foreign].groupby(keys)[["injected", "found", "false"]].sum().join(
        R[~R.foreign].groupby(keys).accepted.sum().rename("own_accepted")).reset_index()
    pooled.to_csv(f"{out_prefix}.csv", index=False)
    R0 = R[(R.snr_floor == 4.5) & (R.cos_floor == 0.5)]
    R0.drop(columns=["snr_floor", "cos_floor"]).to_csv(f"{out_prefix}_units.csv", index=False)
    F = R0[R0.foreign].groupby(["cond", "residual", "selection"])[["injected", "found", "false"]].sum()
    F["found_share"] = F.found / F.injected
    F["false_per_injected"] = F.false / F.injected
    Own = R0[~R0.foreign].groupby(["cond", "residual", "selection"]).accepted.sum().rename("own_accepted")
    pd.set_option("display.width", 200)
    print(F.join(Own).round(4).to_string())


if __name__ == "__main__":
    main()
