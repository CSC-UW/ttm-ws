"""Which accepted fits of the ground-truth units circus-omp's fix adds or removes in the per-tetrode carry.

For two arms (default C_omp_stock and C_omp_fixed), over windows 0 to 11: per ground-truth unit,
accepted fits within 10 samples of one of its ground-truth spikes (true) and the others (false), and
for both kinds, a histogram of the interval from each accepted fit to the nearest other accepted fit
of the same unit.

Run: [BAKE_REFERENCE=aligned_seed] .venv/bin/python investigations/carry-matchers/fixed_extra.py [A B]
Writes results/fixed_extra_units<tag>.csv and results/fixed_extra_interval<tag>.csv, <tag> being
empty for the global-median hybrid and _aligned_seed for the aligned, re-seeded one.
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
TOL = 10
EDGES = np.array([45, 60, 90, 150, 300, 900, 3000, 10**12])


def nearest_gap(q, ref):
    if ref.size == 0:
        return np.full(q.size, 10**12)
    j = np.clip(np.searchsorted(ref, q), 1, ref.size - 1)
    return np.minimum(np.abs(ref[j] - q), np.abs(ref[j - 1] - q))


def window(w, gt):
    mw = (gt["frame"] >= w * bk.WIN) & (gt["frame"] < (w + 1) * bk.WIN)
    sp = {a: np.load(R / a / f"spikes_w{w:02d}.npz") for a in ARMS}
    units, hist = [], []
    for i in np.unique(gt["unit"][mw]):
        g = np.sort(gt["frame"][mw][gt["unit"][mw] == i])
        row = {"w": w, "gt": int(i), "n_gt": g.size}
        for a, z in sp.items():
            f = np.sort(z["frame"][(z["unit"] == 1000 + i) & (z["reason"] == 0)]).astype(np.int64)
            true = nearest_gap(f, g) <= TOL
            gap = np.full(f.size, 10**12 - 1)
            if f.size > 1:
                d = np.diff(f)
                gap[1:] = d
                gap[:-1] = np.minimum(gap[:-1], d)
            row[f"true_{a}"], row[f"false_{a}"] = int(true.sum()), int((~true).sum())
            for kind, m in (("true", true), ("false", ~true)):
                hist.append(pd.DataFrame({"arm": a, "kind": kind, "lo_ms": EDGES[:-1] / 30.0,
                                          "n": np.histogram(gap[m], EDGES)[0]}))
        units.append(row)
    return units, pd.concat(hist)


def main():
    gt = dict(np.load(bk.BAKE / "gt.npz"))
    res = Parallel(n_jobs=12)(delayed(window)(w, gt) for w in range(12))
    u = pd.DataFrame([r for rows, _ in res for r in rows]).drop(columns="w").groupby("gt").sum()
    a, b = ARMS
    for k in ("true", "false"):
        u[f"{k}_added"] = u[f"{k}_{b}"] - u[f"{k}_{a}"]
    for arm in ARMS:
        u[f"precision_{arm}"] = u[f"true_{arm}"] / (u[f"true_{arm}"] + u[f"false_{arm}"])
    u.reset_index().to_csv(OUT / f"fixed_extra_units{TAG}.csv", index=False, float_format="%.4f")
    h = pd.concat([d for _, d in res]).groupby(["arm", "kind", "lo_ms"]).n.sum().unstack(["arm", "kind"])
    h.columns = [f"{k}_{arm}" for arm, k in h.columns]
    h.reset_index().to_csv(OUT / f"fixed_extra_interval{TAG}.csv", index=False, float_format="%.2f")
    print(u[[f"true_{a}", f"false_{a}", "true_added", "false_added"]].sum().to_string())
    print(h.to_string())


if __name__ == "__main__":
    main()
