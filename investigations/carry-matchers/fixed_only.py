"""The ground-truth units' accepted fits that one arm has and the other lacks, with how many are true.

For two arms (default C_omp_stock and C_omp_fixed) over windows 0 to 11: each ground-truth unit's
accepted fits in arm B are split into shared (arm A accepted the same unit within TOL samples) and
B-only, and likewise for arm A. A fit is true when one of its unit's ground-truth spikes lies within
10 samples. Each B-only fit gets arm A's status there, as in
investigations/carry-large-amplitudes/extra_fits.py: a fit of the same unit not accepted and why, an
accepted fit of another unit, a fit of another unit not accepted, or nothing. Each fit also gets its
stored amplitude over the unit's median accepted amplitude in the window, snr and peeled cosine; the
interval to the nearest shared fit of its unit (for shared fits, the nearest other); and whether the
arm accepted a fit of another unit of the tetrode within 15 samples.

Run: [BAKE_REFERENCE=aligned_seed] .venv/bin/python investigations/carry-matchers/fixed_only.py [A B]
Writes results/fixed_only<tag>.csv (per class), results/fixed_only_status<tag>.csv (per class and
status) and results/fixed_only_bins<tag>.csv (B-only fits by snr and peeled cosine bins).
"""

import pathlib
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "carry-bakeoff"))
import _bake as bk  # noqa: E402

R = bk.BAKE / "matchers"
OUT = pathlib.Path(__file__).parent / "results"
TAG = "" if bk.REFERENCE == "global" else f"_{bk.REFERENCE}"
ARMS = tuple(sys.argv[1:3]) if len(sys.argv) > 2 else ("C_omp_stock", "C_omp_fixed")
TOL, GT_TOL, COINC = 9, 10, 15
STATUS = {1: "same_unit_snr_or_floor", 2: "same_unit_shape", 3: "same_unit_refractory", 5: "same_unit_bad_period"}


def dist_to(sorted_ref, q):
    if sorted_ref.size == 0:
        return np.full(q.size, 10**12)
    j = np.clip(np.searchsorted(sorted_ref, q), 1, max(sorted_ref.size - 1, 1))
    j0 = np.clip(j - 1, 0, sorted_ref.size - 1)
    j = np.clip(j, 0, sorted_ref.size - 1)
    return np.minimum(np.abs(sorted_ref[j] - q), np.abs(sorted_ref[j0] - q))


def window(w, gt):
    mw = (gt["frame"] >= w * bk.WIN) & (gt["frame"] < (w + 1) * bk.WIN)
    sp = {a: dict(np.load(R / a / f"spikes_w{w:02d}.npz")) for a in ARMS}
    grp = {a: dict(zip(*(lambda b: (b["ids"].tolist(), b["group"].tolist()))(np.load(R / a / f"bankin_w{w:02d}.npz"))))
           for a in ARMS}
    rows = []
    for own, oth in ((ARMS[1], ARMS[0]), (ARMS[0], ARMS[1])):
        d, o = sp[own], sp[oth]
        acc, o_acc = d["reason"] == 0, o["reason"] == 0
        g_of = np.array([grp[own][int(u)] for u in d["unit"]])
        acc_fr, acc_un, acc_g = d["frame"][acc], d["unit"][acc], g_of[acc]
        order = np.argsort(o["frame"], kind="stable")
        of_s = o["frame"][order]
        for i in np.unique(gt["unit"][mw]):
            u = 1000 + int(i)
            m = acc & (d["unit"] == u)
            f = d["frame"][m].astype(np.int64)
            if f.size == 0:
                continue
            g = np.sort(gt["frame"][mw][gt["unit"][mw] == i])
            true = dist_to(g, f) <= GT_TOL
            shared = dist_to(np.sort(o["frame"][o_acc & (o["unit"] == u)]), f) <= TOL
            status = np.full(f.size, "shared", dtype=object)
            for j in np.flatnonzero(~shared):
                lo, hi = np.searchsorted(of_s, f[j] - TOL), np.searchsorted(of_s, f[j] + TOL, side="right")
                c = order[lo:hi]
                same = c[o["unit"][c] == u]
                if same.size:
                    k = same[np.argmin(np.abs(o["frame"][same] - f[j]))]
                    status[j] = STATUS.get(int(o["reason"][k]), f"same_unit_reason_{int(o['reason'][k])}")
                elif c.size and o_acc[c].any():
                    status[j] = "other_unit_accepted"
                elif c.size:
                    status[j] = "other_unit_not_accepted"
                else:
                    status[j] = "none"
            ref = np.sort(f[shared])
            gap = dist_to(ref, f).astype(float)
            if ref.size > 1 and shared.any():
                k2 = np.searchsorted(ref, f[shared])
                left = np.where(k2 > 0, f[shared] - ref[np.clip(k2 - 1, 0, ref.size - 1)], 10**12)
                right = np.where(k2 + 1 < ref.size, ref[np.clip(k2 + 1, 0, ref.size - 1)] - f[shared], 10**12)
                gap[shared] = np.minimum(left, right)
            tet = grp[own][u]
            om = (acc_g == tet) & (acc_un != u)
            coinc = dist_to(np.sort(acc_fr[om]), f) <= COINC
            a = d["a"][m]
            rows.append(pd.DataFrame({"arm": own, "w": w, "gt": int(i), "shared": shared, "status": status,
                                      "true": true, "a_rel": a / np.median(a), "snr": d["snr"][m],
                                      "cos_pl": d["cos_pl"][m], "gap_ms": gap / bk.FS * 1e3,
                                      "coincident": coinc}))
    return pd.concat(rows, ignore_index=True)


def main():
    gt = dict(np.load(bk.BAKE / "gt.npz"))
    T = pd.concat(Parallel(n_jobs=12)(delayed(window)(w, gt) for w in range(12)), ignore_index=True)
    T["kind"] = np.where(T.shared, T.arm + "_shared", T.arm + "_only")

    def summary(df):
        return pd.Series({"fits": len(df), "true": df["true"].mean(), "a_rel_median": df.a_rel.median(),
                          "snr_median": df.snr.median(), "cos_pl_median": df.cos_pl.median(),
                          "gap_under_3ms": (df.gap_ms < 3).mean(), "gap_under_10ms": (df.gap_ms < 10).mean(),
                          "coincident": df.coincident.mean()})

    T["windows"] = np.where(T.w == 0, "0", "1-11")
    S = pd.concat([T.groupby(["windows", "kind"]).apply(summary, include_groups=False),
                   T.assign(windows="0-11").groupby(["windows", "kind"]).apply(summary, include_groups=False)])
    S.reset_index().to_csv(OUT / f"fixed_only{TAG}.csv", index=False, float_format="%.4f")
    only = T[~T.shared]
    st = only.groupby(["arm", "status"]).agg(fits=("true", "size"), true=("true", "mean")).reset_index()
    st.to_csv(OUT / f"fixed_only_status{TAG}.csv", index=False, float_format="%.4f")
    bo = only[only.arm == ARMS[1]].copy()
    bo["snr_bin"] = pd.cut(bo.snr, [0, 4.5, 5, 5.5, 6, 7, np.inf], right=False)
    bo["cos_bin"] = pd.cut(bo.cos_pl, [-1, 0.5, 0.55, 0.6, 0.7, 1.01], right=False)
    bins = bo.groupby(["snr_bin", "cos_bin"], observed=True).agg(fits=("true", "size"), true=("true", "mean"))
    bins.reset_index().astype(str).to_csv(OUT / f"fixed_only_bins{TAG}.csv", index=False)
    pd.set_option("display.width", 250)
    print(S.to_string())
    print(st.to_string())
    print(bins.to_string())


if __name__ == "__main__":
    main()
