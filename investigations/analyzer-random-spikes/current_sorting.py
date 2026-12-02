"""TTM-003-48H isolation distance and L-ratio on every spike, and weighted and weighted + scaled from draws, on the
sorting re-made on 2026-11-09. Rebuilds the projections exactly as weighted_vs_all.py did (same analyzer, PCA fit,
draws; every spike's projections go to <scratch dir>/all_pcs.npy, about 12 GB), then adds the scaled estimate: each
D2 times (m - p - 2)/(m - 1) * (N - 1)/(N - p - 2), m = the unit's drawn spikes, N = its total, p = features.
Writes current_sorting_units.csv; current_estimates.py adds the plain estimate and the summary.

    ~/projects/ttm-ws/.venv/bin/python current_sorting.py <scratch dir on /nvme> <out dir>
"""

import pathlib
import sys
import time

import numpy as np
import pandas as pd
import scipy.stats
import spikeinterface as si
from ttm.sorting import create_group_sparse_analyzer

RUN = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/main"
CAPS = (500, 2000, 5000, 20000)
SEEDS = (0, 1, 2, 3, 4)
EXT = {"waveforms": {"ms_before": 1.0, "ms_after": 2.0},
       "principal_components": {"n_components": 5, "mode": "by_channel_local"}}


def d2(X, mu, VI, step=1_000_000):
    out = np.empty(len(X))
    for i in range(0, len(X), step):
        d = X[i:i + step] - mu
        out[i:i + step] = np.einsum("ij,jk,ik->i", d, VI, d)
    return out


def iso_lr(D2, p, w=None, n_own_total=None, n_own=None):
    """As isolation_l_ratio in weighted_vs_all.py, from precomputed D2 of the other spikes."""
    sf = scipy.stats.chi2.sf(D2, p)
    if w is None:
        lr = sf.sum() / n_own
        n = min(n_own, len(D2))
        iso = np.partition(D2, n - 1)[n - 1] if n >= 2 else np.nan
        return iso, lr
    lr = (w * sf).sum() / n_own_total
    n = min(n_own_total, w.sum())
    o = np.argsort(D2)
    k = np.searchsorted(np.cumsum(w[o]), n - 0.5)
    return D2[o][min(k, len(o) - 1)], lr


def main():
    scratch, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    scratch.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    si.set_global_job_kwargs(n_jobs=48, chunk_duration="1s", progress_bar=False)
    rec = si.load(f"{RUN}/binary")
    sorting = si.load(f"{RUN}/sorting")

    allp = scratch / "all_pcs.npy"
    t0 = time.time()
    az = create_group_sparse_analyzer(sorting, rec, format="memory", return_in_uV=False, n_jobs=48, seed=0)
    az.compute({"random_spikes": {"method": "uniform", "max_spikes_per_unit": 5000, "seed": 0}, **EXT})
    pc = az.get_extension("principal_components")
    print(f"analyzer in {(time.time() - t0) / 60:.1f} min", flush=True)
    if not allp.exists():
        t0 = time.time()
        pc.run_for_all_spikes(file_path=allp)
        print(f"all-spike projections in {(time.time() - t0) / 60:.1f} min", flush=True)
    P = np.load(allp, mmap_mode="r")
    idx = az.get_extension("random_spikes").get_data()
    print(f"random spikes against all-spike projections: max |diff| "
          f"{np.abs(P[idx] - pc.data['pca_projection']).max():.2e}", flush=True)

    labels = sorting.to_spike_vector()["unit_index"]
    group = np.asarray(sorting.get_property("group"))
    nch = {g: int(np.sum(az.sparsity.mask[np.flatnonzero(group == g)[0]])) for g in np.unique(group)}
    rows = []
    t0 = time.time()
    for g in np.unique(group):
        units = np.flatnonzero(group == g)
        if len(units) < 2:
            continue
        sel = np.flatnonzero(np.isin(labels, units))
        X = np.asarray(P[sel][:, :, :nch[g]]).reshape(len(sel), -1).astype(np.float64)
        p = X.shape[1]
        lab = labels[sel]
        by_unit = {u: np.flatnonzero(lab == u) for u in units}
        N = {u: len(by_unit[u]) for u in units}
        for u in units:
            others = np.concatenate([by_unit[v] for v in units if v != u])
            own = X[by_unit[u]]
            D2 = d2(X[others], own.mean(0), np.linalg.inv(np.cov(own.T)))
            iso, lr = iso_lr(D2, p, n_own=N[u])
            row = {"unit": sorting.unit_ids[u], "tetrode": int(g) + 1, "p": p, "n_spikes": N[u],
                   "n_other": len(others), "iso_all": iso, "lr_all": lr}
            for cap in CAPS:
                for seed in SEEDS:
                    rng = np.random.default_rng([seed, cap])
                    draw = {v: rng.choice(by_unit[v], size=min(cap, N[v]), replace=False) for v in units}
                    o = np.concatenate([draw[v] for v in units if v != u])
                    w = np.concatenate([np.full(len(draw[v]), N[v] / len(draw[v])) for v in units if v != u])
                    own_d = X[draw[u]]
                    m = len(own_d)
                    D2d = d2(X[o], own_d.mean(0), np.linalg.inv(np.cov(own_d.T)))
                    row[f"iso_w_{cap}_s{seed}"], row[f"lr_w_{cap}_s{seed}"] = iso_lr(
                        D2d, p, w=w, n_own_total=N[u])
                    f = (m - p - 2) / (m - 1) * (N[u] - 1) / (N[u] - p - 2) if m - p - 2 > 0 else np.nan
                    row[f"iso_ws_{cap}_s{seed}"], row[f"lr_ws_{cap}_s{seed}"] = iso_lr(
                        D2d * f, p, w=w, n_own_total=N[u])
            rows.append(row)
        print(f"TT{int(g) + 1}: {len(units)} units, {len(sel):,} spikes, p = {p}, {time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out / "current_sorting_units.csv", index=False)


if __name__ == "__main__":
    main()
