"""All estimates on the sorting re-made on 2026-11-09, from the projections current_sorting.py saved: plain (capped,
as SpikeInterface computes them), weighted, and weighted + scaled, against the every-spike values in its
current_sorting_units.csv. Same draws as current_sorting.py and weighted_vs_all.py (rng [seed, cap], units in
order). Writes current_estimates_units.csv and current_estimates_summary.csv (median errors, unit counts and the
lowest Spearman rank correlation over seeds).

    ~/projects/ttm-ws/.venv/bin/python current_estimates.py <scratch dir>/all_pcs.npy <out dir>
"""

import pathlib
import sys

import numpy as np
import pandas as pd
import scipy.stats
import spikeinterface as si
from current_sorting import CAPS, RUN, SEEDS, d2, iso_lr


def main():
    allp, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    rec = si.load(f"{RUN}/binary")
    sorting = si.load(f"{RUN}/sorting")
    exact = pd.read_csv(out / "current_sorting_units.csv")
    exact["unit"] = exact["unit"].astype(str)
    exact = exact.set_index("unit")
    P = np.load(allp, mmap_mode="r")
    labels = sorting.to_spike_vector()["unit_index"]
    group = np.asarray(sorting.get_property("group"))
    ch_groups = rec.get_channel_groups()
    rows = []
    for g in np.unique(group):
        units = np.flatnonzero(group == g)
        if len(units) < 2:
            continue
        nch = int(np.sum(ch_groups == g))
        sel = np.flatnonzero(np.isin(labels, units))
        X = np.asarray(P[sel][:, :, :nch]).reshape(len(sel), -1).astype(np.float64)
        p = X.shape[1]
        lab = labels[sel]
        by_unit = {u: np.flatnonzero(lab == u) for u in units}
        N = {u: len(by_unit[u]) for u in units}
        for u in units:
            uid = str(sorting.unit_ids[u])
            assert exact.loc[uid, "p"] == p and exact.loc[uid, "n_spikes"] == N[u]
            row = {"unit": uid, "tetrode": int(g) + 1, "p": p, "n_spikes": N[u],
                   "n_other": exact.loc[uid, "n_other"], "iso_all": exact.loc[uid, "iso_all"],
                   "lr_all": exact.loc[uid, "lr_all"]}
            for cap in CAPS:
                for seed in SEEDS:
                    rng = np.random.default_rng([seed, cap])
                    draw = {v: rng.choice(by_unit[v], size=min(cap, N[v]), replace=False) for v in units}
                    o = np.concatenate([draw[v] for v in units if v != u])
                    w = np.concatenate([np.full(len(draw[v]), N[v] / len(draw[v])) for v in units if v != u])
                    own_d = X[draw[u]]
                    m = len(own_d)
                    D2d = d2(X[o], own_d.mean(0), np.linalg.inv(np.cov(own_d.T)))
                    row[f"iso_cap_{cap}_s{seed}"], row[f"lr_cap_{cap}_s{seed}"] = iso_lr(D2d, p, n_own=m)
                    row[f"iso_w_{cap}_s{seed}"], row[f"lr_w_{cap}_s{seed}"] = iso_lr(D2d, p, w=w, n_own_total=N[u])
                    f = (m - p - 2) / (m - 1) * (N[u] - 1) / (N[u] - p - 2) if m - p - 2 > 0 else np.nan
                    row[f"iso_ws_{cap}_s{seed}"], row[f"lr_ws_{cap}_s{seed}"] = iso_lr(
                        D2d * f, p, w=w, n_own_total=N[u])
            rows.append(row)
        print(f"TT{int(g) + 1} done", flush=True)
    d = pd.DataFrame(rows).set_index("unit")
    d.to_csv(out / "current_estimates_units.csv")

    # current_sorting.py's weighted and scaled values must be reproduced exactly (same draws, same projections).
    cols = [c for c in exact.columns if c.startswith(("iso_w_", "lr_w_", "iso_ws_", "lr_ws_"))]
    diff = ((d.loc[exact.index, cols] - exact[cols]).abs() / exact[cols].abs()).max().max()
    print(f"max relative difference from current_sorting.py's weighted and scaled values: {diff:.2e}")

    defined = d["n_spikes"] < d["n_other"]
    print(f"{len(d)} units on tetrodes with 2+ units; isolation distance defined for {int(defined.sum())}")
    summ = []
    for metric in ("iso", "lr"):
        keep = defined if metric == "iso" else pd.Series(True, index=d.index)
        ex = d.loc[keep, f"{metric}_all"]
        for cap in CAPS:
            for kind in ("cap", "w", "ws"):
                est = d.loc[keep, [f"{metric}_{kind}_{cap}_s{s}" for s in SEEDS]]
                r = est.sub(ex, axis=0).div(ex.abs(), axis=0).median(axis=1)
                rank = min(scipy.stats.spearmanr(est.iloc[:, i], ex, nan_policy="omit").statistic
                           for i in range(len(SEEDS)))
                summ.append({"metric": metric, "cap": cap, "estimate": kind, "units": int(r.notna().sum()),
                             "median_abs_rel_error_pct": round(100 * float(r.abs().median()), 2),
                             "median_rel_error_pct": round(100 * float(r.median()), 2),
                             "spearman_min": round(float(rank), 3)})
    s = pd.DataFrame(summ)
    s.to_csv(out / "current_estimates_summary.csv", index=False)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
