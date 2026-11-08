"""Per unit and window, the median amplitude of the unit's accepted fits, and how many fits each candidate
guard rule would flag: over 10 times that median (the replay's rule), over 10 times the median of the
previous window, and over a fixed 10.

Arguments: output folder. Writes guard_medians_<exp>.csv (unit, window) and guard_rules.csv (per
recording)."""
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

TD = "/nvme/neuropixels/tetrode_data"
S = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38"}
OUT = sys.argv[1]
BOUND = 10.0


def window(run, w):
    z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
    unit, a = z["unit"], z["a"].astype(np.float64)
    reason = z["reason_carry"] if "reason_carry" in z.files else z["reason"]
    acc = reason == 0
    d = pd.DataFrame({"unit": unit, "a": a, "acc": acc, "bad": reason == 5})
    g = d[d.acc].groupby("unit").a
    med = pd.DataFrame({"median": g.median(), "accepted": g.size()})
    tot = d.groupby("unit").agg(fits=("a", "size"), over_fixed=("a", lambda v: int((v > BOUND).sum())),
                                max_a=("a", "max"))
    m = med.join(tot, how="outer").reset_index()
    m.insert(0, "w", w)
    return m, d[["unit", "a"]]


rules = []
for exp, ses in S.items():
    run = f"{TD}/{ses}/sortings_carry/main"
    n_w = 96
    res = Parallel(n_jobs=16)(delayed(window)(run, w) for w in range(n_w))
    meds = pd.concat([r[0] for r in res], ignore_index=True)
    meds.to_csv(f"{OUT}/guard_medians_{exp}.csv", index=False, float_format="%.5g")
    prev = meds.set_index(["w", "unit"])["median"]
    n_same = n_prev = n_fixed = n_fixed_not_same = n_same_not_fixed = n_fits = 0
    for w, (m, d) in enumerate(res):
        med_same = d.unit.map(m.set_index("unit")["median"])
        p = prev.xs(w - 1, level="w") if w > 0 else pd.Series(dtype=float)
        med_prev = d.unit.map(p)
        same = (d.a > BOUND * med_same).to_numpy()
        prv = (d.a > BOUND * med_prev).to_numpy()
        fixed = (d.a > BOUND).to_numpy()
        n_fits += len(d)
        n_same += same.sum()
        n_prev += prv.sum()
        n_fixed += fixed.sum()
        n_fixed_not_same += (fixed & ~same).sum()
        n_same_not_fixed += (same & ~fixed).sum()
    q = meds["median"].dropna()
    big = meds[meds.accepted >= 100]["median"]
    rules.append({"exp": exp, "fits": n_fits, "flag_10x_same_window_median": n_same,
                  "flag_10x_previous_window_median": n_prev, "flag_fixed_10": n_fixed,
                  "fixed_not_same": n_fixed_not_same, "same_not_fixed": n_same_not_fixed,
                  "median_of_medians": q.median(), "medians_p1": q.quantile(0.01), "medians_p99": q.quantile(0.99),
                  "medians_min": q.min(), "medians_max": q.max(),
                  "medians_100plus_p1": big.quantile(0.01), "medians_100plus_p99": big.quantile(0.99),
                  "medians_100plus_min": big.min(), "medians_100plus_max": big.max()})
    print(rules[-1], flush=True)
pd.DataFrame(rules).to_csv(f"{OUT}/guard_rules.csv", index=False, float_format="%.4g")
